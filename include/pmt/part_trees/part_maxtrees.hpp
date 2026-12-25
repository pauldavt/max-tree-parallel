#pragma once

// Part max-trees: turn a partitioned graph (partition.hpp) into the max-tree of
// the whole image: an injective max-tree of the image (of some order by
// value), one node per pixel. One task per part, on the part's nodes numbered 0, 1, ... (so that
// its union-find arrays are dense):
//
// 1. Sort the part's edges on value(a) only, by its sort key
//    (detail::sort_key, which orders floating-point and signed values too)
//    minus the part's lowest one: counting sort, one pass if the part's keys
//    span up to 2^16, else LSD radix with digits of up to 11 bits. Edges with equal
//    value(a) stay in any order.
// 2. Union-find, as Berger et al., over the edges in decreasing value(a). For
//    edge (a, b) with a and b in different sets, with lowest nodes la and lb:
//    lb gets parent a (a itself, not la: a gets at most one child per edge
//    of its own, so the in-degree is bounded by the connectivity). If
//    partition_graph fixed lb's parent (lb is then the lowest node of its
//    component in the part, of value value(a): edges of equal value(a) come
//    in any order), la takes that parent over first. Sets are joined by
//    rank, the set root keeping its lowest node, la. A set's lowest node has
//    no parent, or a fixed one.
//    Ranks stay below 64: a rank grows only when two roots of equal rank r
//    join, so by induction a root of rank r holds at least 2^r nodes (path
//    compression changes neither roots nor set sizes). A part has fewer than
//    2^57 nodes (checked), so ranks are at most 56 and fit in 6 bits, next to
//    a 57-bit node number in one 64-bit word, for 32- and 64-bit indices.
//    Among pixels of equal value, which is whose parent depends on the order
//    of the edges: the result is the injective max-tree of some order of the
//    pixels (by value, ties in the order of the edges), not always the one
//    by (value, index).
// 3. Write the parents back as pixel indices.
//
// Every pixel's parent then has a lower or equal value, or the pixel is the
// root.
//
// Files: edge_sort.hpp (step 1), union_by_rank.hpp (step 2).

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "pmt/common/buffer.hpp"
#include "pmt/common/prefetch.hpp"
#include "pmt/common/sort_key.hpp"
#include "pmt/part_trees/edge_sort.hpp"
#include "pmt/part_trees/union_by_rank.hpp"
#include "pmt/partition/partition.hpp"
#include "pmt/parallel/numa.hpp"
#include "pmt/tile/tile_maxtrees.hpp"

namespace pmt {

// Buffers reused between calls to part_maxtrees.
template <class Index = std::uint32_t>
struct PartWorkspace {
    Buffer<BasicEdge<Index>> sorted;  // per edge
    Buffer<std::uint32_t> digits;   // per edge: key of value(a) - lowest key of the part
    Buffer<std::uint64_t> digits64; // the same, for 64-bit value keys (double, 64-bit integers)
    Buffer<std::uint64_t> set;      // per node: union-find (see detail::kSetRoot)
    // Per edge: scratch of the sort (detail::sort_edges), on the part's node.
    // Pages are touched only by parts whose sort needs them (keys spanning
    // more than 2^16), so u8 and u16 images never touch them.
    Buffer<detail::EdgeSortItem<BasicEdge<Index>, std::uint32_t>> sort_a, sort_b;
    Buffer<detail::EdgeSortItem<BasicEdge<Index>, std::uint64_t>> sort_a64, sort_b64;

    // Wall time of the last call's steps, in milliseconds. Parts are done
    // in parallel: per step, the slowest part's time.
    struct Timings {
        double sort = 0;        // step 1 (with the set's initialization)
        double union_find = 0;  // steps 2 and 3
    } timings;
    std::vector<Timings> part_timings;  // per part
};

namespace detail {

// part_maxtrees for an image of n_pixels pixels, values in pixel_code_t (T).
template <class T, class Index>
void part_trees(std::size_t n_pixels, PartitionedGraph<T, Index>& pg, PartWorkspace<Index>& ws,
                const numa::Topology& topology) {
    using ValueKey = typename PartitionedGraph<T, Index>::ValueKey;
    // Digits of the sort: value keys relative to the part's lowest one.
    using Digit = std::conditional_t<sizeof(ValueKey) <= 4, std::uint32_t, std::uint64_t>;
    const std::size_t k = pg.k, E = pg.edges.size();
    if (k > 1 && pg.bound_key.size() != k - 1) throw std::invalid_argument("part_maxtrees: missing bounds");
    if (pg.parent.size() != n_pixels || pg.offsets.size() != k + 1 || pg.node_offsets.size() != k + 1 ||
        pg.edge_values.size() != E || pg.nodes.size() != pg.node_offsets[k] ||
        pg.node_parent.size() != pg.nodes.size())
        throw std::invalid_argument("part_maxtrees: graph does not match image");
    for (std::size_t p = 0; p < k; ++p)
        if (pg.node_offsets[p + 1] - pg.node_offsets[p] > detail::kNodeMask)
            throw std::invalid_argument("part_maxtrees: a part has 2^57 nodes or more");
    ws.sorted.resize(E);
    Buffer<Digit>& ws_digits = [&]() -> Buffer<Digit>& {
        if constexpr (std::is_same_v<Digit, std::uint32_t>) return ws.digits;
        else return ws.digits64;
    }();
    ws_digits.resize(E);
    using Item = detail::EdgeSortItem<BasicEdge<Index>, Digit>;
    auto [sort_a, sort_b] = [&]() -> std::pair<Buffer<Item>&, Buffer<Item>&> {
        if constexpr (std::is_same_v<Digit, std::uint32_t>) return {ws.sort_a, ws.sort_b};
        else return {ws.sort_a64, ws.sort_b64};
    }();
    // Only if a part could need them: keys of 1- and 2-byte values span at
    // most 2^16, a single counting pass.
    const bool scratch = sizeof(ValueKey) > 2;
    if (scratch) {
        sort_a.resize(E);
        sort_b.resize(E);
    }
    ws.set.resize(pg.nodes.size());
    Index* parent = pg.parent.data();

    // NUMA: parts are split into one contiguous range per node (as for the
    // part graphs in partition_graph); each part's max-tree is built by its
    // node's threads.
    const std::vector<std::size_t> part_split = topology.split(k);

    ws.part_timings.assign(k, {});
    using Clock = std::chrono::steady_clock;
    auto ms_since = [](Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); };
    topology.parallel_for(
        std::span<const std::size_t>(part_split),
        [&](std::size_t p) {
            auto t0 = Clock::now();
            const std::size_t begin = pg.offsets[p], n = pg.offsets[p + 1] - begin;
            const std::size_t node_begin = pg.node_offsets[p], m = pg.node_offsets[p + 1] - node_begin;
            const Index* nodes = pg.nodes.data() + node_begin;
            Index* local_parent = pg.node_parent.data() + node_begin;
            std::uint64_t* set = ws.set.data() + node_begin;
            for (std::size_t i = 0; i < m; ++i) set[i] = detail::kSetRoot | i;

            // 1. Sort on the key of value(a), relative to the part's lowest
            //    key (the part's own range, which for floating-point values
            //    is much narrower than the range between its bounds).
            const T* values = pg.edge_values.data() + begin;
            Digit* digits = ws_digits.data() + begin;
            Digit lo = std::numeric_limits<Digit>::max(), hi = 0;
            for (std::size_t i = 0; i < n; ++i) {
                const auto key = static_cast<Digit>(detail::sort_key(values[i]));
                digits[i] = key;
                lo = std::min(lo, key);
                hi = std::max(hi, key);
            }
            if (n == 0) lo = hi = 0;
            if (lo != 0)
                for (std::size_t i = 0; i < n; ++i) digits[i] -= lo;
            BasicEdge<Index>* sorted = ws.sorted.data() + begin;
            thread_local std::vector<std::size_t> count;
            Item* a = scratch ? sort_a.data() + begin : nullptr;
            Item* b = scratch ? sort_b.data() + begin : nullptr;
            detail::sort_edges(pg.edges.data() + begin, digits, n, static_cast<Digit>(hi - lo), sorted, a, b, count);
            ws.part_timings[p].sort = ms_since(t0);
            t0 = Clock::now();

            // 2. Union-find in decreasing value(a). The endpoints' set words
            //    and parents are prefetched 64 edges ahead: random accesses
            //    whose addresses are known in advance (most endpoints are
            //    their own set's root and lowest node). Measured 2-3x faster.
            constexpr std::size_t kAhead = 64;
            for (std::size_t i = n; i-- > 0;) {
                if (i >= kAhead) {
                    const BasicEdge<Index> e = sorted[i - kAhead];
                    detail::prefetch(set + e.a);
                    detail::prefetch(set + e.b);
                    detail::prefetch(local_parent + e.a);
                    detail::prefetch(local_parent + e.b);
                }
                detail::union_edge(sorted[i].a, sorted[i].b, set, local_parent, PartitionedGraph<T, Index>::kFixed,
                                   nodes, parent);
            }

            // 3. Parents as pixel indices.
            for (std::size_t i = 0; i < m; ++i) {
                const Index q = local_parent[i];
                if (q != i && q != PartitionedGraph<T, Index>::kFixed) parent[nodes[i]] = nodes[q];
            }
            ws.part_timings[p].union_find = ms_since(t0);
        });
    ws.timings = {};
    for (const auto& t : ws.part_timings) {
        ws.timings.sort = std::max(ws.timings.sort, t.sort);
        ws.timings.union_find = std::max(ws.timings.union_find, t.union_find);
    }
}

}  // namespace detail

// Completes pg.parent into the max-tree of the image (see the top of this
// file). Uses pg.node_parent as scratch.
template <class T, class Index>
void part_maxtrees(ImageView<T> image, PartitionedGraph<pixel_code_t<T>, Index>& pg, PartWorkspace<Index>& ws,
                   const numa::Topology& topology = *numa::Topology::system()) {
    detail::part_trees(image.size(), pg, ws, topology);
}

// Max-tree of the whole image (in pg.parent, indices of type Index) from the
// max-trees of its tiles: partition into k parts, then the part max-trees.
template <class T, class Index>
void image_maxtree(ImageView<T> image, const std::vector<TileMaxTree<pixel_code_t<T>>>& tiles, Connectivity conn,
                   unsigned k, PartitionedGraph<pixel_code_t<T>, Index>& pg, PartWorkspace<Index>& ws,
                   const numa::Topology& topology = *numa::Topology::system()) {
    partition_graph(image, tiles, conn, k, pg, topology);
    part_maxtrees(image, pg, ws, topology);
}

}  // namespace pmt
