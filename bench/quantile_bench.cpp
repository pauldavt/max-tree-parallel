// The bounds between parts (step 2 of partition_graph): the histogram method
// (radix select) against sampling with c k log2(k) samples, for k = 1, 2, 4,
// ..., 128 and several c, on power-law noise.
//
// Usage: quantile_bench [log2 pixels = 22] [reps = 5] [threads = all]
//                       [images = 3]
//
// Per k and method: the median time of the step (PartitionedGraph::timings::
// quantiles), and the balance of the parts: the largest part's edges over the
// mean (1.00: perfect), the worst over `images` noise images of each case.
// The part max-trees run one thread per part, so its time follows the largest part.

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <type_traits>
#include <vector>


#include "pmt/common/connectivity.hpp"
#include "pmt/partition/partition.hpp"
#include "pmt/tile/tile_maxtree.hpp"
#include "pmt/tile/tiling.hpp"
#include "support/noise.hpp"

namespace {

using namespace pmt;

double median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

constexpr unsigned kMaxK = 128;
const double kFactors[] = {4, 16, 64, 256, 1024};  // c of the Sample method

struct Result {
    std::vector<double> ms;  // over images and reps
    double balance = 0;      // worst largest / mean part edges
};

template <class T>
void run(const char* name, Shape shape, Connectivity conn, int reps, int images) {
    constexpr int kMethods = 1 + static_cast<int>(std::size(kFactors));  // histogram, then the c's
    std::vector<std::vector<Result>> results;                            // [k index][method]
    for (unsigned k = 1; k <= kMaxK; k *= 2) results.emplace_back(kMethods);
    for (int img_nr = 0; img_nr < images; ++img_nr) {
        const auto noise = power_law_noise(shape, 2.0, 1000 + static_cast<std::uint64_t>(img_nr));
        Image<T> image(shape);
        if constexpr (std::is_floating_point_v<T>) {
            image.data.assign(noise.data.begin(), noise.data.end());
        } else {
            const auto q = quantize_u16(noise);
            image.data.assign(q.data.begin(), q.data.end());
        }
        const auto trees = compute_tile_maxtrees(image.view(), make_tiles(image.shape), conn);
        PartitionedGraph<pixel_code_t<T>> pg;
        std::size_t ki = 0;
        for (unsigned k = 1; k <= kMaxK; k *= 2, ++ki)
            for (int m = 0; m < kMethods; ++m) {
                const auto method = m == 0 ? QuantileMethod::Histogram : QuantileMethod::Sample;
                if (m > 0) pg.sample_factor = kFactors[m - 1];
                auto& res = results[ki][static_cast<std::size_t>(m)];
                for (int r = -1; r < reps; ++r) {  // r == -1: untimed
                    if (method == QuantileMethod::Sample)
                        partition_graph<QuantileMethod::Sample>(image.view(), trees, conn, k, pg);
                    else
                        partition_graph(image.view(), trees, conn, k, pg);
                    if (r >= 0) res.ms.push_back(pg.timings.quantiles);
                }
                std::size_t largest = 0;
                for (unsigned p = 0; p < k; ++p) largest = std::max(largest, pg.offsets[p + 1] - pg.offsets[p]);
                const double mean = static_cast<double>(pg.offsets[k]) / k;
                res.balance = std::max(res.balance, mean > 0 ? static_cast<double>(largest) / mean : 1.0);
            }
    }
    std::printf("\n%s: %dx%dx%d, %d image(s), median of %d runs each\n", name, shape.size[0], shape.size[1],
                shape.size[2], images, reps);
    std::printf("  ms, largest part / mean\n     k  %16s", "histogram");
    for (double c : kFactors) {
        char head[32];
        std::snprintf(head, sizeof head, "sample c=%g", c);
        std::printf("  %16s", head);
    }
    std::printf("\n");
    std::size_t ki = 0;
    for (unsigned k = 1; k <= kMaxK; k *= 2, ++ki) {
        std::printf("  %4u", k);
        for (int m = 0; m < kMethods; ++m) {
            const auto& res = results[ki][static_cast<std::size_t>(m)];
            std::printf("  %7.2f ms %5.2f", median(res.ms), res.balance);
        }
        std::printf("\n");
    }
    std::printf("  samples at k = %u:", kMaxK);
    for (double c : kFactors) std::printf(" %zu", detail::sample_count(kMaxK, c));
    std::printf("\n");
}

}  // namespace

int main(int argc, char** argv) {
    const int log2_pixels = argc > 1 ? std::atoi(argv[1]) : 22;
    const int reps = argc > 2 ? std::max(1, std::atoi(argv[2])) : 5;
    const int threads = argc > 3 ? std::atoi(argv[3]) : static_cast<int>(pmt::numa::available_threads());
    const int images = argc > 4 ? std::max(1, std::atoi(argv[4])) : 3;
    pmt::numa::ThreadLimit control(static_cast<std::size_t>(threads));
    std::printf("quantile_bench: 2^%d pixels, %d threads\n", log2_pixels, threads);
    const int n = log2_pixels;
    const Shape s2{{1 << (n / 2), 1 << (n - n / 2), 1}};
    const int a = n / 3, b = (n - a) / 2, c = n - a - b;
    const Shape s3{{1 << a, 1 << b, 1 << c}};
    run<std::uint16_t>("2d4 uint16", s2, Connectivity::C4, reps, images);
    run<std::uint16_t>("3d6 uint16", s3, Connectivity::C6, reps, images);
    run<float>("2d8 float32", s2, Connectivity::C8, reps, images);
    run<float>("3d26 float32", s3, Connectivity::C26, reps, images);
}
