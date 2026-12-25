// The direct area filter (criterion area >= lambda, the root kept) on
// max-trees of power-law noise (16-bit, injective trees from image_maxtree;
// 2D 4-connected and 3D 6-connected), for several lambda, two ways with the
// same w and plus:
//   rootfix:        the generic rootfix (attribute/rootfix.hpp) with
//                   w(x) = f(x) if m(x), else 0 (the lowest uint16), and max
//   direct_filter:  filter/direct.hpp (rootfix_direct,
//                   attribute/rootfix_direct.hpp: specialized for that w and
//                   plus, any criterion)
//   increasing:     direct_filter_increasing (rootfix_direct_increasing;
//                   area >= lambda is increasing)
// The edges and the areas are computed once per image, outside the timings;
// each method keeps its own workspace. They run interleaved, rep after rep;
// times are medians. The results must agree.
//
// Usage: filter_bench [log2 pixels = 22] [reps = 7] [threads = all]

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <span>
#include <string>
#include <vector>

#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/leaffix.hpp"
#include "pmt/attribute/rootfix.hpp"
#include "pmt/common/buffer.hpp"
#include "pmt/common/connectivity.hpp"
#include "pmt/filter/direct.hpp"
#include "pmt/part_trees/part_maxtrees.hpp"
#include "pmt/partition/partition.hpp"
#include "pmt/tile/tile_maxtrees.hpp"
#include "pmt/tile/tiling.hpp"
#include "support/noise.hpp"

namespace {

using namespace pmt;
using Index = std::uint32_t;
using T = std::uint16_t;
using Clock = std::chrono::steady_clock;

double ms_since(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

double median(std::vector<double> t) {
    std::sort(t.begin(), t.end());
    return t[t.size() / 2];
}

Buffer<Index> maxtree(const Image<T>& image, Connectivity c) {
    const auto tiles = make_tiles(image.shape);
    const auto trees = compute_tile_maxtrees(image.view(), tiles, c);
    PartitionedGraph<pixel_code_t<T>, Index> pg;
    PartWorkspace<Index> ws;
    image_maxtree(image.view(), trees, c, static_cast<unsigned>(pmt::numa::available_threads()), pg, ws);
    return std::move(pg.parent);
}

}  // namespace

int main(int argc, char** argv) {
    const int log2_pixels = argc > 1 ? std::atoi(argv[1]) : 22;
    const int reps = argc > 2 ? std::max(1, std::atoi(argv[2])) : 7;
    const unsigned available = static_cast<unsigned>(pmt::numa::available_threads());
    const unsigned threads = argc > 3 ? std::max(1, std::atoi(argv[3])) : available;
    if (log2_pixels < 6 || log2_pixels > 30) {
        std::cerr << "usage: filter_bench [log2 pixels = 22] [reps = 7] [threads = all]\n";
        return EXIT_FAILURE;
    }
    pmt::numa::ThreadLimit limit(threads);
    std::cout << "filter_bench: 2^" << log2_pixels << " pixels, " << threads << " threads, " << reps
              << " reps, NUMA nodes: " << numa::Topology::system()->size() << "\n"
              << "parallel loops: " << pmt::numa::parallel_backend() << "\n"
              << "times in ms (median) of the filter step alone\n";

    struct Case {
        const char* name;
        Shape shape;
        Connectivity c;
    };
    const int l2 = log2_pixels, l3 = log2_pixels / 3;
    const std::vector<Case> cases = {
        {"2d4", Shape{{1 << ((l2 + 1) / 2), 1 << (l2 / 2), 1}}, Connectivity::C4},
        {"3d6", Shape{{1 << (l2 - 2 * l3), 1 << l3, 1 << l3}}, Connectivity::C6},
    };
    for (const Case& cs : cases) {
        const Image<T> image = quantize_u16(power_law_noise(cs.shape, 2.0, 1));
        const std::size_t n = image.data.size();
        const Buffer<Index> parent_buf = maxtree(image, cs.c);
        const std::span<const Index> parent(parent_buf.data(), n);
        const std::span<const T> f(image.data);
        const auto topology = numa::Topology::system();
        const Buffer<TreeEdge<Index>> sorted = sort_edges<Index>(parent, *topology);
        const std::span<const TreeEdge<Index>> edges(sorted.data(), sorted.size());
        Buffer<Index> area(n);
        leaffix<Index>(
            edges, std::span<Index>(area), [](Index) { return Index{1}; },
            [](Index a, Index b) { return static_cast<Index>(a + b); }, topology);
        std::cout << "\n" << cs.name << " " << cs.shape.size[0] << "x" << cs.shape.size[1] << "x" << cs.shape.size[2]
                  << "\n"
                  << std::setw(10) << "lambda" << std::setw(9) << "kept %" << std::setw(10) << "rootfix"
                  << std::setw(16) << "direct_filter" << std::setw(10) << "speedup" << std::setw(12)
                  << "increasing" << std::setw(10) << "speedup" << "\n";
        ScanWorkspace<Index> ws_rootfix, ws_direct, ws_increasing;
        for (std::uint64_t lambda : {std::uint64_t{2}, std::uint64_t{16}, std::uint64_t{1024}, std::uint64_t{n / 64}}) {
            const std::uint64_t lam = std::min<std::uint64_t>(lambda, n);  // the root (area n) is kept
            const auto m = [&](Index v) { return area[v] >= lam; };
            std::size_t kept = 0;
            for (std::size_t v = 0; v < n; ++v) kept += m(static_cast<Index>(v));
            // Buffers (huge pages also in THP madvise mode), written in full by every run.
            Buffer<T> out_rootfix(n), out_direct(n), out_increasing(n);
            std::vector<double> generic, direct, increasing;
            for (int r = 0; r < reps; ++r) {
                auto t0 = Clock::now();
                rootfix<Index>(
                    edges, std::span<T>(out_rootfix), [&](Index v) { return m(v) ? f[v] : T{0}; },
                    [](T a, T b) { return std::max(a, b); }, topology, &ws_rootfix);
                generic.push_back(ms_since(t0));
                t0 = Clock::now();
                direct_filter<T, Index>(f, edges, m, std::span<T>(out_direct), topology, &ws_direct);
                direct.push_back(ms_since(t0));
                t0 = Clock::now();
                direct_filter_increasing<T, Index>(f, edges, m, std::span<T>(out_increasing), topology,
                                                   &ws_increasing);
                increasing.push_back(ms_since(t0));
            }
            if (out_rootfix != out_direct || out_rootfix != out_increasing) {
                std::cerr << "MISMATCH: the results differ (lambda " << lambda << ")\n";
                return EXIT_FAILURE;
            }
            const double g = median(generic), d = median(direct), inc = median(increasing);
            std::cout << std::fixed << std::setprecision(2) << std::setw(10) << lambda << std::setw(9)
                      << 100.0 * static_cast<double>(kept) / static_cast<double>(n) << std::setw(10) << g
                      << std::setw(16) << d << std::setw(10) << g / d << std::setw(12) << inc << std::setw(10)
                      << g / inc << "\n";
        }
    }
    return EXIT_SUCCESS;
}
