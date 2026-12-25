// Computes tile-wise injective max-trees (16-bit indices, tiles in parallel) of
// 4-megapixel power-law noise (beta = 2) for 2D 4/8- and 3D 6/26-connectivity,
// then the injective max-tree of the whole image: the graph is partitioned
// into k parts (k = thread count), whose max-trees are built in parallel. Parallel on
// the thread pool, per NUMA node (numa::Topology::system()); the optional
// argument limits the thread count (numa::ThreadLimit).

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>


#include "pmt/common/connectivity.hpp"
#include "pmt/part_trees/part_maxtrees.hpp"
#include "pmt/partition/partition.hpp"
#include "pmt/tile/tile_maxtrees.hpp"
#include "support/noise.hpp"
#include "support/maxtree_union_find.hpp"
#include "support/verify.hpp"

namespace {

using namespace pmt;
using Clock = std::chrono::steady_clock;

double ms_since(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

template <class F>
auto timed(double& best_ms, int repeats, F&& f) {
    auto t0 = Clock::now();
    auto r = f();
    best_ms = ms_since(t0);
    for (int i = 1; i < repeats; ++i) {
        t0 = Clock::now();
        r = f();
        best_ms = std::min(best_ms, ms_since(t0));
    }
    return r;
}

bool run(const Image<std::uint16_t>& image, Connectivity conn, unsigned threads) {
    const auto tiles = make_tiles(image.shape);
    std::size_t max_tile = 0;
    for (const auto& t : tiles) max_tile = std::max(max_tile, t.shape.count());

    double par_ms = 0, ser_ms = 0;
    const int repeats = 5;
    const auto par = timed(par_ms, repeats, [&] { return compute_tile_maxtrees(image.view(), tiles, conn); });
    // One thread: every loop on the calling thread.
    const auto one_node = numa::Topology::serial();
    const auto ser = timed(ser_ms, repeats, [&] { return compute_tile_maxtrees(image.view(), tiles, conn, *one_node); });

    bool ok = true;
    for (std::size_t i = 0; i < par.size(); ++i) {
        const auto& t = par[i];
        const std::span<const std::uint16_t> f = t.values;
        if (const std::string err = check_maxtree(f, t.tree); !err.empty()) {
            std::cerr << "  tile " << i << ": " << err << '\n';
            ok = false;
        }
        if (t.tree.parent != ser[i].tree.parent || t.tree.order != ser[i].tree.order) {
            std::cerr << "  tile " << i << ": parallel and serial results differ\n";
            ok = false;
        }
    }

    // Whole-image max-tree: partition into k = threads parts, then part max-trees
    // (best of `repeats`, buffers reused).
    const unsigned k = std::min(threads, 65536u);
    PartitionedGraph<std::uint16_t> pg;
    PartWorkspace<> ws;
    double part_ms = 1e300, trees_ms = 1e300, total_ms = 1e300;
    for (int r = 0; r < repeats; ++r) {
        const auto t0 = Clock::now();
        const auto trees = compute_tile_maxtrees(image.view(), tiles, conn);
        const auto t1 = Clock::now();
        partition_graph(image.view(), trees, conn, k, pg);
        const auto t2 = Clock::now();
        part_maxtrees(image.view(), pg, ws);
        total_ms = std::min(total_ms, ms_since(t0));
        part_ms = std::min(part_ms, std::chrono::duration<double, std::milli>(t2 - t1).count());
        trees_ms = std::min(trees_ms, ms_since(t2));
    }
    std::size_t largest = 0, graph_nodes = 0;
    for (unsigned p = 0; p < k; ++p) largest = std::max(largest, pg.offsets[p + 1] - pg.offsets[p]);
    for (const auto& g : pg.tiles) graph_nodes += g.nodes.size();

    // Reference: union-find over the whole image, one thread.
    double ref_ms = 0;
    const auto ref = timed(ref_ms, 1, [&] {
        return compute_maxtree_union_find<std::uint16_t, std::uint32_t>(image.data, image.shape, conn);
    });
    // The part max-trees may pick other pixels among equal values: compare max-trees.
    const auto image_tree = node_tree<std::uint16_t>(image.data, pg.parent);
    const bool tree_ok = !image_tree.empty() && image_tree == node_tree<std::uint16_t>(image.data, ref.parent);
    if (!tree_ok) std::cerr << "  whole-image max-tree differs from the union-find reference\n";
    ok &= tree_ok;

    const auto& s = image.shape.size;
    const auto& ts = tiles.front().shape.size;
    std::cout << name(conn) << ": image " << s[0] << 'x' << s[1] << 'x' << s[2] << ", " << tiles.size()
              << " tiles of ~" << ts[0] << 'x' << ts[1] << 'x' << ts[2] << " (max " << max_tile
              << " px)\n"
              << "  1 thread: " << ser_ms << " ms, " << threads << " threads: " << par_ms
              << " ms, speedup " << ser_ms / par_ms << '\n'
              << "  whole image, " << k << " parts (" << graph_nodes << " graph nodes, " << pg.n_edges()
              << " edges, largest part " << largest << "): partition " << part_ms << " ms, part max-trees " << trees_ms << " ms, total with tile trees "
              << total_ms << " ms\n"
              << "  reference union-find (1 thread): " << ref_ms << " ms, speedup " << ref_ms / total_ms << ", "
              << (ok ? "OK" : "FAILED") << '\n';
    return ok;
}

}  // namespace

int main(int argc, char** argv) {
    const auto available = static_cast<unsigned>(numa::available_threads());
    const unsigned threads =
        argc > 1 ? std::max(1u, static_cast<unsigned>(std::atoi(argv[1]))) : available;
    pmt::numa::ThreadLimit limit(threads);
    std::cout << "threads: " << threads << ", NUMA nodes: " << numa::Topology::system()->size() << '\n';
    const double beta = 2.0;

    // 4 megapixels each (2^22); extents are powers of two for the FFT.
    auto t0 = Clock::now();
    const auto img2d = quantize_u16(power_law_noise(Shape{{2048, 2048, 1}}, beta, 1));
    const auto img3d = quantize_u16(power_law_noise(Shape{{128, 128, 256}}, beta, 2));
    std::cout << "noise generation: " << ms_since(t0) << " ms\n";

    bool ok = true;
    ok &= run(img2d, Connectivity::C4, threads);
    ok &= run(img2d, Connectivity::C8, threads);
    ok &= run(img3d, Connectivity::C6, threads);
    ok &= run(img3d, Connectivity::C26, threads);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
