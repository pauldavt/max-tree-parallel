// Area filter of a greyscale 2D image or 3D volume: reads any image OpenCV can
// read, of 8- or 16-bit integers (unsigned or signed), 32-bit signed integers
// or 32- or 64-bit floats, and with OpenCV 5 also 32-bit unsigned and 64-bit
// integers (e.g. PNG, TIFF, PFM; colour is converted to grey first, in the
// same type); a multi-page TIFF is a 3D volume, one slice per page (all of one
// size and type). Computes its max-tree in parallel (tile trees, partition, part max-trees:
// pmt/maxtree.hpp), filters it (direct rule by default,
// pmt/filter/direct.hpp, or subtractive,
// pmt/filter/subtractive.hpp) and writes the result in the input's type and file format (the output's
// extension is replaced by the input's).
//
// Usage: area_filter <input image> <output image> <lambda> [4|8|6|26] [threads = all]
//                    [direct|subtractive = direct]
//   lambda:   minimum area (pixels, voxels in 3D) of the peaks kept
//   4|8|6|26: connectivity: 4 or 8 in 2D, 6 or 26 in 3D (default: 4 in 2D,
//             6 in 3D; 6 or 26 on a 2D image is 4 or 8)
//   threads:  thread count (default: all)
//   rule:     direct (area opening: each pixel takes the value of its nearest
//             kept node) or subtractive (a removed node lowers its subtree by
//             its contrast). Area only grows towards the root, so both give
//             the same image; direct is faster (bench/filter_bench.cpp), and
//             subtractive is kept as a cross-check

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <span>
#include <string>
#include <vector>

#include <opencv2/core.hpp>
#include <opencv2/imgcodecs.hpp>

#include "pmt/attributes.hpp"
#include "pmt/filters.hpp"
#include "pmt/image.hpp"
#include "pmt/maxtree.hpp"

namespace {

using namespace pmt;
using Clock = std::chrono::steady_clock;

double ms_since(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

// Filters the slices `pages` (one channel of type T, all of one size: one
// slice is a 2D image) in place, as one image.
template <class T>
void filter(std::vector<cv::Mat>& pages, std::uint64_t lambda, Connectivity conn, bool subtractive) {
    const int w = pages[0].cols, h = pages[0].rows, d = static_cast<int>(pages.size());
    Image<T> image(Shape{{w, h, d}});
    for (int z = 0; z < d; ++z)
        for (int y = 0; y < h; ++y) {
            const T* row = pages[static_cast<std::size_t>(z)].ptr<T>(y);
            std::copy(row, row + w, image.data.begin() + static_cast<std::ptrdiff_t>(image.index(0, y, z)));
        }
    if constexpr (std::is_floating_point_v<T>) {
        if (std::any_of(image.data.begin(), image.data.end(), [](T v) { return std::isnan(v); }))
            throw std::invalid_argument("the image holds NaN");
    }

    // Max-tree of the whole image, one node per pixel.
    auto t0 = Clock::now();
    const auto tree = maxtree(image, conn);
    const double maxtree_ms = ms_since(t0);

    std::vector<T> out(image.data.size());
    const std::span<const std::uint32_t> parent(tree.data(), tree.size());
    double sort_ms = 0, area_ms = 0, last_ms = 0;
    t0 = Clock::now();
    {
        // The areas (leaffix), then the direct rule (every pixel takes the
        // value of its nearest ancestor-or-self of area >= lambda) or the
        // subtractive rule (a node of area < lambda lowers its subtree by its
        // contrast).
        using Index = std::uint32_t;
        auto t1 = Clock::now();
        const auto sorted = sort_edges<Index>(parent);
        const std::span<const TreeEdge<Index>> edges(sorted.data(), sorted.size());
        sort_ms = ms_since(t1);
        t1 = Clock::now();
        std::vector<Index> area(out.size());
        leaffix<Index>(
            edges, std::span<Index>(area), [](Index) { return Index{1}; }, [](Index a, Index b) { return a + b; });
        area_ms = ms_since(t1);
        t1 = Clock::now();
        const std::span<const T> f(image.data);
        if (subtractive) {
            subtractive_filter<T, Index>(f, parent, edges, [&](Index v) { return area[v] >= lambda; }, std::span<T>(out));
        } else {
            const std::uint64_t lam = std::min<std::uint64_t>(lambda, out.size());  // the root (area n) is kept
            direct_filter_increasing<T, Index>(f, edges, [&](Index v) { return area[v] >= lam; }, std::span<T>(out));
        }
        last_ms = ms_since(t1);
    }
    const double filter_ms = ms_since(t0);

    for (int z = 0; z < d; ++z)
        for (int y = 0; y < h; ++y) {
            const auto row = out.begin() + static_cast<std::ptrdiff_t>(image.index(0, y, z));
            std::copy(row, row + w, pages[static_cast<std::size_t>(z)].ptr<T>(y));
        }
    std::cout << "max-tree: " << maxtree_ms << " ms (" << make_tiles(image.shape).size() << " tiles)\n"
              << "filter:   " << filter_ms << " ms (edge sort " << sort_ms << ", area " << area_ms
              << (subtractive ? ", subtract " : ", propagate ") << last_ms << ")\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0]
                  << " <input image> <output image> <lambda> [4|8|6|26 = 4 in 2D, 6 in 3D] [threads = all]"
                     " [direct|subtractive = direct]\n";
        return EXIT_FAILURE;
    }
    const std::string input = argv[1];
    // The output has the input's file format.
    std::filesystem::path out_path(argv[2]);
    out_path.replace_extension(std::filesystem::path(input).extension());
    const std::string output = out_path.string();
    const long long lambda = std::atoll(argv[3]);
    int c = argc > 4 ? std::atoi(argv[4]) : 0;  // 0: the default, once the image's dimension is known
    const std::string rule = argc > 6 ? argv[6] : "direct";
    if (lambda < 1 || (argc > 4 && c != 4 && c != 8 && c != 6 && c != 26) ||
        (rule != "direct" && rule != "subtractive")) {
        std::cerr << "lambda must be at least 1, the connectivity 4, 8, 6 or 26 and the rule direct or subtractive\n";
        return EXIT_FAILURE;
    }
    const bool subtractive = rule == "subtractive";
    const unsigned available = static_cast<unsigned>(pmt::numa::available_threads());
    const unsigned threads = argc > 5 ? std::max(1u, static_cast<unsigned>(std::atoi(argv[5]))) : available;
    pmt::numa::ThreadLimit limit(threads);

    // Every page (several: the slices of a 3D volume); any depth, any
    // channels: colour becomes grey below, in the same type.
    std::vector<cv::Mat> pages;
    if (!cv::imreadmulti(input, pages, cv::IMREAD_UNCHANGED) || pages.empty() || pages[0].empty()) {
        std::cerr << "cannot read " << input << '\n';
        return EXIT_FAILURE;
    }
    for (cv::Mat& mat : pages) {
        if (mat.channels() >= 3) {  // BGR or BGRA: luma as cvtColor's, in any depth; alpha ignored
            const cv::Mat weights = (cv::Mat_<double>(1, 4) << 0.114, 0.587, 0.299, 0.0);
            cv::Mat grey;
            cv::transform(mat, grey, weights.colRange(0, mat.channels()).clone());
            mat = grey;
        } else if (mat.channels() == 2) {  // grey and alpha
            cv::extractChannel(mat, mat, 0);
        }
    }
    const cv::Mat& mat = pages[0];
    for (const cv::Mat& page : pages) {
        if (page.size() != mat.size() || page.depth() != mat.depth()) {
            std::cerr << input << ": the pages differ in size or type\n";
            return EXIT_FAILURE;
        }
    }
    const bool volume = pages.size() > 1;
    if (c == 0) c = volume ? 6 : 4;
    if (volume && (c == 4 || c == 8)) {
        std::cerr << input << " is a 3D volume (" << pages.size() << " pages): the connectivity must be 6 or 26\n";
        return EXIT_FAILURE;
    }
    const char* type = nullptr;
    switch (mat.depth()) {
        case CV_8U: type = "uint8"; break;
        case CV_8S: type = "int8"; break;
        case CV_16U: type = "uint16"; break;
        case CV_16S: type = "int16"; break;
        case CV_32S: type = "int32"; break;
        case CV_32F: type = "float32"; break;
        case CV_64F: type = "float64"; break;
#ifdef CV_64U  // OpenCV 5
        case CV_32U: type = "uint32"; break;
        case CV_64U: type = "uint64"; break;
        case CV_64S: type = "int64"; break;
#endif
        default:
            std::cerr << "unsupported pixel type (8-, 16-, 32- or 64-bit integers, 32- or 64-bit floats)\n";
            return EXIT_FAILURE;
    }
    std::cout << input << ": " << mat.cols << "x" << mat.rows;
    if (volume) std::cout << "x" << pages.size();
    std::cout << ", " << type << ", lambda " << lambda << ", "
              << rule << ", " << c << "-connectivity, " << threads << " threads, NUMA nodes "
              << numa::Topology::system()->size() << '\n'
              << "parallel loops: " << pmt::numa::parallel_backend() << '\n';

    const Connectivity conn = c == 4   ? Connectivity::C4
                              : c == 8 ? Connectivity::C8
                              : c == 6 ? Connectivity::C6
                                       : Connectivity::C26;
    const auto lam = static_cast<std::uint64_t>(lambda);
    const auto t0 = Clock::now();
    try {
        switch (mat.depth()) {
            case CV_8U: filter<std::uint8_t>(pages, lam, conn, subtractive); break;
            case CV_8S: filter<std::int8_t>(pages, lam, conn, subtractive); break;
            case CV_16U: filter<std::uint16_t>(pages, lam, conn, subtractive); break;
            case CV_16S: filter<std::int16_t>(pages, lam, conn, subtractive); break;
            case CV_32S: filter<std::int32_t>(pages, lam, conn, subtractive); break;
            case CV_32F: filter<float>(pages, lam, conn, subtractive); break;
#ifdef CV_64U  // OpenCV 5
            case CV_32U: filter<std::uint32_t>(pages, lam, conn, subtractive); break;
            case CV_64U: filter<std::uint64_t>(pages, lam, conn, subtractive); break;
            case CV_64S: filter<std::int64_t>(pages, lam, conn, subtractive); break;
#endif
            default: filter<double>(pages, lam, conn, subtractive); break;
        }
    } catch (const std::exception& e) {
        std::cerr << input << ": " << e.what() << '\n';
        return EXIT_FAILURE;
    }
    std::cout << "total:    " << ms_since(t0) << " ms\n";

    // Several pages: a multi-page file (TIFF).
    if (!(volume ? cv::imwrite(output, pages) : cv::imwrite(output, mat))) {
        std::cerr << "cannot write " << output << '\n';
        return EXIT_FAILURE;
    }
    std::cout << "wrote " << output << '\n';
    return EXIT_SUCCESS;
}
