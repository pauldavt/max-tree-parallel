// Attributes of every node of a max-tree (of power-law noise in 2D and 3D, a
// ramp and uniform noise in 2D), the simple
// sequential pass (which needs an order with every node after its parent)
// against the parallel version (parents only), with one thread and with all
// threads:
//   sort:    sort_edges, the edges by parent that leaffix and rootfix take
//            (not included in their times)
//   leaffix: area (leaffix_sequential against leaffix)
//   rootfix: depth (rootfix_sequential against rootfix, tree contraction)
//
// Usage: attribute_bench [log2 pixels = 22] [reps = 5] [threads = all] [u16|float = u16]
// (the pixel type of the noise images)
// Times are the median of `reps` runs.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <memory>
#include <random>
#include <span>
#include <string>
#include <vector>


#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/leaffix.hpp"
#include "pmt/attribute/rootfix.hpp"
#include "pmt/common/buffer.hpp"
#include "pmt/common/connectivity.hpp"
#include "pmt/tile/tile_maxtree.hpp"
#include "support/noise.hpp"
#include "support/maxtree_union_find.hpp"
#include "support/sequential_scans.hpp"

namespace {

using namespace pmt;
using Index = std::uint32_t;
using Clock = std::chrono::steady_clock;

template <class F>
double median_ms(int reps, F&& f) {
    std::vector<double> t;
    for (int r = 0; r < reps; ++r) {
        const auto t0 = Clock::now();
        f();
        t.push_back(std::chrono::duration<double, std::milli>(Clock::now() - t0).count());
    }
    std::sort(t.begin(), t.end());
    return t[t.size() / 2];
}

struct Tree {
    std::string name;
    std::vector<Index> parent;
    std::vector<Index> order;
};

// A 2D image of `shape`: a ramp (values rising with the pixel index, so the
// max-tree is a chain through every pixel) or uniform noise (many leaves on
// a deep trunk).
Image<float> synthetic_image(const Shape& shape, bool ramp, std::uint64_t seed) {
    Image<float> image(shape);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<float> uniform(0.0f, 1.0f);
    for (std::size_t i = 0; i < image.data.size(); ++i)
        image.data[i] = ramp ? static_cast<float>(i) : uniform(rng);
    return image;
}

template <class T>
Tree maxtree(const Image<T>& image, Connectivity conn, const std::string& what) {
    auto mt = compute_maxtree_union_find<T, Index>(image.data, image.shape, conn);
    return {what + " " + std::string(name(conn)), std::move(mt.parent), std::move(mt.order)};
}

std::size_t depth(const Tree& t) {
    Buffer<Index> d(t.parent.size());
    std::size_t max = 0;
    for (const Index v : t.order) {
        d[v] = t.parent[v] == v ? 0 : d[t.parent[v]] + 1;
        max = std::max<std::size_t>(max, d[v]);
    }
    return max;
}

// Times sequential(attr) and parallel(attr, topology) (one thread, then all
// threads) and checks that they agree.
template <class Sequential, class Parallel>
bool run(const Tree& t, const char* scan, int reps, Sequential&& sequential, Parallel&& parallel) {
    const std::size_t n = t.parent.size();
    // Buffers (huge pages also in THP madvise mode), written in full by every run.
    Buffer<Index> expected(n), attr(n);
    const double simple = median_ms(reps, [&] { sequential(std::span<Index>(expected)); });
    const auto one_node = numa::Topology::serial();
    const double one = median_ms(reps, [&] { parallel(std::span<Index>(attr), one_node); });
    bool ok = attr == expected;
    std::fill(attr.begin(), attr.end(), Index{0});
    const double par = median_ms(reps, [&] { parallel(std::span<Index>(attr), numa::Topology::system()); });
    ok &= attr == expected;

    std::cout << std::left << std::setw(30) << t.name << std::setw(9) << scan << std::right << std::setw(10) << n
              << std::setw(10) << depth(t) << std::fixed << std::setprecision(1) << std::setw(10) << simple
              << std::setw(10) << one << std::setw(10) << par << std::setw(9) << std::setprecision(2)
              << simple / par << "x" << std::setw(7) << (ok ? "OK" : "WRONG") << '\n';
    return ok;
}

bool run(const Tree& t, int reps) {
    const auto one = [](Index) { return Index{1}; };
    const auto plus = [](Index a, Index b) { return a + b; };

    // The edge sort, once per tree (timed on its own).
    const auto one_node = numa::Topology::serial();
    Buffer<TreeEdge<Index>> sorted;
    const double sort1 = median_ms(reps, [&] { sorted = sort_edges<Index>(t.parent, *one_node); });
    const double sort = median_ms(reps, [&] { sorted = sort_edges<Index>(t.parent); });
    const std::span<const TreeEdge<Index>> edges(sorted.data(), sorted.size());
    std::cout << std::left << std::setw(30) << t.name << std::setw(9) << "sort" << std::right << std::setw(10)
              << t.parent.size() << std::setw(10) << depth(t) << std::setw(10) << "-" << std::fixed
              << std::setprecision(1) << std::setw(10) << sort1 << std::setw(10) << sort << '\n';

    bool ok = run(
        t, "leaffix", reps,
        [&](std::span<Index> area) { leaffix_sequential<Index>(t.parent, t.order, area, one, plus); },
        [&](std::span<Index> area, std::shared_ptr<const numa::Topology> topology) {
            leaffix<Index>(edges, area, one, plus, std::move(topology));
        });
    ok &= run(
        t, "rootfix", reps,
        [&](std::span<Index> depth) { rootfix_sequential<Index>(t.parent, t.order, depth, one, plus); },
        [&](std::span<Index> depth, std::shared_ptr<const numa::Topology> topology) {
            rootfix<Index>(edges, depth, one, plus, std::move(topology));
        });
    return ok;
}

}  // namespace

int main(int argc, char** argv) {
    const int log2n = argc > 1 ? std::atoi(argv[1]) : 22;
    const int reps = argc > 2 ? std::max(1, std::atoi(argv[2])) : 5;
    const int available = static_cast<int>(numa::available_threads());
    const int threads = argc > 3 ? std::max(1, std::atoi(argv[3])) : available;
    pmt::numa::ThreadLimit limit(static_cast<std::size_t>(threads));
    if (log2n < 6 || log2n > 30) {
        std::cerr << "log2 pixels must be in [6, 30]\n";
        return EXIT_FAILURE;
    }
    const std::string type = argc > 4 ? argv[4] : "u16";
    if (type != "u16" && type != "float") {
        std::cerr << "pixel type must be u16 or float\n";
        return EXIT_FAILURE;
    }
    std::cout << "pixels: 2^" << log2n << " " << type << ", reps: " << reps << " (median), threads: " << threads
              << ", NUMA nodes: " << numa::Topology::system()->size() << "\n"
              << "parallel loops: " << pmt::numa::parallel_backend() << "\n\n";

    // 2D: square; 3D: 2^k x 2^k x 2^(log2n - 2k), as cubic as possible.
    const int a2 = log2n / 2;
    const int a3 = log2n / 3;
    const Shape shape2d{{1 << a2, 1 << (log2n - a2), 1}};
    const Shape shape3d{{1 << a3, 1 << a3, 1 << (log2n - 2 * a3)}};
    std::vector<Tree> trees;
    for (int d : {2, 3}) {
        const Shape& shape = d == 2 ? shape2d : shape3d;
        const Connectivity conn = d == 2 ? Connectivity::C4 : Connectivity::C6;
        const std::string what = "noise " + std::to_string(d) + "D";
        Image<float> noise = power_law_noise(shape, 2.0, static_cast<std::uint64_t>(d - 1));
        trees.push_back(type == "float" ? maxtree(noise, conn, what) : maxtree(quantize_u16(noise), conn, what));
    }

    std::cout << std::left << std::setw(30) << "tree" << std::setw(9) << "scan" << std::right << std::setw(10)
              << "nodes" << std::setw(10) << "depth" << std::setw(10) << "simple" << std::setw(10) << "par 1"
              << std::setw(10) << "par" << std::setw(10) << "speedup" << '\n'
              << std::setw(59) << "" << std::setw(10) << "ms" << std::setw(10) << "ms" << std::setw(10) << "ms"
              << std::setw(10) << "vs simple" << '\n';
    bool ok = true;
    for (const bool ramp : {true, false}) {
        const Image<float> image = synthetic_image(shape2d, ramp, 3);
        const std::string what = ramp ? "ramp 2D" : "uniform 2D";
        trees.push_back(type == "float" ? maxtree(image, Connectivity::C4, what)
                                        : maxtree(quantize_u16(image), Connectivity::C4, what));
    }
    for (const Tree& t : trees) ok &= run(t, reps);
    std::cout << "\nsort: sort_edges (input of leaffix and rootfix, not in their times); leaffix: area;\n"
                 "rootfix: depth (tree contraction).\n"
                 "simple: the sequential version (1 thread, needs the order), par 1: the parallel\n"
                 "version on 1 thread, par: on all threads; speedup = simple / par\n";
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
