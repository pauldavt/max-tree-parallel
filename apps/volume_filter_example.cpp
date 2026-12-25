// Direct volume filter on a synthetic 1-megapixel float32 image (the C++
// version of python/volume_filter_example.py): bright Gaussian blobs of many
// sizes on a little noise. Writes the input, the filtered image and their
// difference side by side in one image, and prints the time of each step.
//
// Usage: volume_filter_example [output = volume_filter.png] [volume = 200] [threads = all]
//   output: .png (default) writes 8 bits, input and output on the input's
//           grey range, the difference on its own; .tif or .tiff writes the
//           float32 values themselves.
//   volume: minimum volume of the peaks kept
//
// The pipeline: the max-tree (pmt/maxtree.hpp), the edges sorted by
// parent (sort_edges), the volume of every node (leaffix) and the direct
// filter (direct_filter_increasing: every pixel takes the value of its
// nearest kept ancestor-or-self; volume grows towards the root, so the
// criterion is increasing).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <span>
#include <string>
#include <vector>

#include <opencv2/core.hpp>
#include <opencv2/imgcodecs.hpp>

#include "pmt/attributes.hpp"
#include "pmt/common/random.hpp"
#include "pmt/filters.hpp"
#include "pmt/image.hpp"
#include "pmt/maxtree.hpp"

namespace {

using namespace pmt;
using Clock = std::chrono::steady_clock;

double ms_since(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

// The volume of a node: the sum of (value - level) over its pixels, level the
// smallest value (a subtree's smallest value is its root's). In oplus, a is
// nearer the root (leaffix's operand order), so a.level <= b.level is the
// level of both, and b's volume is lifted to it: all terms are non-negative,
// stable in float.
struct Volume {
    std::uint32_t area;
    float level;
    float volume;
};

Volume w(float value) { return {1, value, 0.0f}; }

Volume oplus(const Volume& a, const Volume& b) {
    return {a.area + b.area, a.level, a.volume + b.volume + static_cast<float>(b.area) * (b.level - a.level)};
}

// Bright Gaussian blobs of radius 2 to 30 on noise in [0, 0.2).
Image<float> synthetic_image(int size) {
    Image<float> image(Shape{{size, size, 1}});
    const Random noise(1), blobs(2);
    for (std::size_t i = 0; i < image.data.size(); ++i) image.data[i] = static_cast<float>(0.2 * noise.uniform(i));
    const int count = 80 * size * size / (512 * 512);  // as many per pixel as the Python example
    for (int b = 0; b < count; ++b) {
        const std::uint64_t k = 4 * static_cast<std::uint64_t>(b);
        const double row = blobs.uniform(k) * size, col = blobs.uniform(k + 1) * size;
        const double radius = 2 + 28 * blobs.uniform(k + 2), height = 0.5 + 0.5 * blobs.uniform(k + 3);
        const int reach = static_cast<int>(std::ceil(5 * radius));  // exp(-12.5): beyond float's notice
        for (int y = std::max(0, static_cast<int>(row) - reach); y < std::min(size, static_cast<int>(row) + reach); ++y)
            for (int x = std::max(0, static_cast<int>(col) - reach); x < std::min(size, static_cast<int>(col) + reach);
                 ++x) {
                const double d2 = (y - row) * (y - row) + (x - col) * (x - col);
                image.data[static_cast<std::size_t>(y) * static_cast<std::size_t>(size) + static_cast<std::size_t>(x)] +=
                    static_cast<float>(height * std::exp(-d2 / (2 * radius * radius)));
            }
    }
    return image;
}

}  // namespace

int main(int argc, char** argv) {
    const std::string output = argc > 1 ? argv[1] : "volume_filter.png";
    const double lambda = argc > 2 ? std::atof(argv[2]) : 200.0;
    const unsigned threads =
        argc > 3 ? std::max(1u, static_cast<unsigned>(std::atoi(argv[3])))
                 : static_cast<unsigned>(numa::available_threads());
    std::string extension = std::filesystem::path(output).extension().string();
    std::transform(extension.begin(), extension.end(), extension.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    const bool tiff = extension == ".tif" || extension == ".tiff";
    if (!tiff && extension != ".png") {
        std::cerr << "Usage: " << argv[0] << " [output.png|output.tif = volume_filter.png] [volume = 200] [threads]\n";
        return EXIT_FAILURE;
    }
    numa::ThreadLimit limit(threads);

    const int size = 1024;
    const Image<float> image = synthetic_image(size);
    const std::size_t n = image.data.size();

    // 1. The max-tree: one node per pixel, parent[x] (a root is its own
    //    parent). No node has more children than the connectivity has
    //    neighbours (4 here).
    const auto start = Clock::now();
    auto t0 = start;
    const auto tree = maxtree(image, Connectivity::C4);
    const std::span<const std::uint32_t> parent(tree.data(), n);
    const double maxtree_ms = ms_since(t0);

    // 2. Its edges, sorted by parent: shared by the scans.
    t0 = Clock::now();
    const auto sorted = sort_edges<std::uint32_t>(parent, *numa::Topology::system());
    const std::span<const TreeEdge<std::uint32_t>> edges(sorted.data(), n);
    const double sort_ms = ms_since(t0);
    const std::span<const float> f(image.data);

    // 3. The volume of every node (a leaffix).
    t0 = Clock::now();
    std::vector<Volume> attr(n);
    leaffix<std::uint32_t>(edges, std::span<Volume>(attr), [&](std::uint32_t v) { return w(f[v]); }, oplus);
    const double volume_ms = ms_since(t0);

    // 4. The direct filter: every pixel takes the value of its nearest
    //    ancestor-or-self of volume >= lambda (the roots always kept).
    t0 = Clock::now();
    std::vector<float> filtered(n);
    direct_filter_increasing<float, std::uint32_t>(
        f, edges, [&](std::uint32_t v) { return attr[v].volume >= lambda || parent[v] == v; },
        std::span<float>(filtered));
    const double filter_ms = ms_since(t0), total_ms = ms_since(start);

    // Input, output and difference side by side, with a gap between them.
    const int gap = 16;
    const auto [lo, hi] = std::minmax_element(f.begin(), f.end());
    float most_removed = 0;
    for (std::size_t i = 0; i < n; ++i) most_removed = std::max(most_removed, f[i] - filtered[i]);
    cv::Mat side(size, 3 * size + 2 * gap, CV_32F, cv::Scalar(tiff ? *hi : 1.0f));
    for (int y = 0; y < size; ++y) {
        float* row = side.ptr<float>(y);
        for (int x = 0; x < size; ++x) {
            const std::size_t i = static_cast<std::size_t>(y) * static_cast<std::size_t>(size) + static_cast<std::size_t>(x);
            const float in = f[i], out = filtered[i], removed = in - out;
            if (tiff) {
                row[x] = in, row[size + gap + x] = out, row[2 * (size + gap) + x] = removed;
            } else {  // on [0, 1]: input and output on the input's range, the difference on its own
                row[x] = (in - *lo) / (*hi - *lo);
                row[size + gap + x] = (out - *lo) / (*hi - *lo);
                row[2 * (size + gap) + x] = most_removed > 0 ? removed / most_removed : 0.0f;
            }
        }
    }
    if (!tiff) side.convertTo(side, CV_8U, 255.0);
    if (!cv::imwrite(output, side)) {
        std::cerr << "cannot write " << output << '\n';
        return EXIT_FAILURE;
    }
    std::size_t changed = 0;
    for (std::size_t i = 0; i < n; ++i) changed += filtered[i] != f[i];
    std::cout << size << "x" << size << " float32, volume >= " << lambda << ", " << threads << " threads\n"
              << "max-tree:  " << maxtree_ms << " ms\n"
              << "edge sort: " << sort_ms << " ms\n"
              << "volume:    " << volume_ms << " ms\n"
              << "filter:    " << filter_ms << " ms\n"
              << "total:     " << total_ms << " ms\n"
              << changed << " pixels changed; wrote " << output << " (input, output, difference; "
              << (tiff ? "float32" : "8-bit") << ")\n";
    return EXIT_SUCCESS;
}
