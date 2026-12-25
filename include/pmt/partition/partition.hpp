#pragma once

// Partitions the image graph into k parts using the tile max-trees. Afterwards
// the max-tree of the whole image follows from k independent part max-trees,
// which can be built in parallel.
//
// 1. Boundary trees. In every tile, the pixels on faces shared with other
//    tiles and all their ancestors form the boundary tree. Every other pixel
//    already has its final parent. The boundary tree's edges ("local edges",
//    child after parent in the tile's order) and the edges between
//    neighbouring pixels of different tiles ("global edges") form a graph
//    whose max-tree, together with the final parents, is that of the image.
// 2. Quantiles. Pixels are ordered by the key (value, index); k - 1 bounds,
//    the quantiles of the keys of the edges' lower endpoints, divide the graph
//    nodes into k parts of about equally many edges (an edge ends up in the
//    part of its lower endpoint). QuantileMethod (a template parameter)
//    picks how: by default by an exact parallel radix select over all edges,
//    with bounds between values where that is within 2% of a part; or by
//    sorting c k log2(k) random edges (cost independent of the image size,
//    largest part up to about 1.06 times the mean). Edges are stored as (a, b) with key(a) < key(b).
// 3. Bisection. Each round splits every range of parts in a lower and an
//    upper half. The connected components of the upper half's nodes are
//    found; the parent of a component's lowest node is the highest
//    lower-half node adjacent to the component, which is now final. An edge
//    (a, b) from lower to upper is replaced by (a, parent of b's component)
//    unless a is that parent, which keeps the graph's max-tree the same. After
//    ceil(log2 k) rounds every edge lies within one part.
//    Since an upper half is a union of whole parts, the components within
//    each part are found once, before the rounds, from the edges inside a
//    part. A round then only touches those components (their lowest nodes)
//    and the few edges between parts ("cross edges"), not the whole graph.
// 4. Gather. The nodes of each part are numbered 0, 1, ... (tile by tile), and
//    each part's edges are written in those numbers, with the value of their
//    lower endpoint, so that the part max-trees work on dense arrays.
//
// The result is a forest of pixel parents (each pixel's parent has a lower
// key, or the pixel is its own parent) plus the graph of each part.
//
// Files: graph.hpp (PartitionedGraph), context.hpp (state shared by the
// steps), boundary.hpp (step 1), quantiles.hpp (step 2), assign.hpp and
// bisection.hpp (step 3), gather.hpp (step 4), union_find.hpp (lock-free
// union-find of step 3).

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include "pmt/common/image.hpp"
#include "pmt/partition/assign.hpp"
#include "pmt/partition/bisection.hpp"
#include "pmt/partition/boundary.hpp"
#include "pmt/partition/bounds.hpp"
#include "pmt/partition/context.hpp"
#include "pmt/partition/gather.hpp"
#include "pmt/partition/graph.hpp"
#include "pmt/partition/quantiles.hpp"
#include "pmt/parallel/numa.hpp"
#include "pmt/tile/tile_maxtrees.hpp"

namespace pmt {

namespace detail {

// partition_graph on the pixels in pixel_code_t (T here).
template <QuantileMethod Method, class T, class Index>
void partition_pixels(PixelView<T> image, const std::vector<TileMaxTree<T>>& tiles, Connectivity conn, unsigned k,
                      PartitionedGraph<T, Index>& out, const numa::Topology& topology) {
    if (k < 1 || k > 65536) throw std::invalid_argument("partition_graph: k must be in 1..65536");
    if (image.size() >= std::numeric_limits<Index>::max())
        throw std::invalid_argument("partition_graph: image too large for its index type");
    const std::size_t N = image.size();
    const PixelView<T> values = image;

    out.k = k;
    out.parent.resize(N);
    out.root.resize(N);
    out.comp.resize(N);
    out.tiles.resize(tiles.size());
    Index* parent = out.parent.data();

    // NUMA: tiles are split into one contiguous range per node, as in
    // compute_tile_maxtrees, and every per-tile step runs on the tile's node.
    PartitionContext<T, Index> c{image, k, out, topology, values, KeyLess<PixelView<T>>{values},
                                 topology.split(tiles.size()), {}};
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    auto lap = [&t0](double& ms) {
        const auto t1 = Clock::now();
        ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        t0 = t1;
    };

    // 1. Glue edges between tiles (pruned, see boundary.hpp), then boundary
    //    trees. The marks: one bit per pixel (word w holds pixels 64 w to
    //    64 w + 63), zeroed in parallel.
    const std::size_t words = (N + 63) / 64;
    out.glue_marks.resize(words);
    std::uint64_t* marks = out.glue_marks.data();
    constexpr std::size_t kChunk = std::size_t{1} << 15;  // words, 256 KiB
    topology.parallel_for((words + kChunk - 1) / kChunk, [&](std::size_t i) {
        std::fill(marks + i * kChunk, marks + std::min(words, (i + 1) * kChunk), std::uint64_t{0});
    });
    c.for_tiles([&](std::size_t t) { find_glue<T, Index>(image, tiles[t], conn, out.tiles[t], marks); });
    c.for_tiles([&](std::size_t t) { reduce_tile<T, Index>(image, tiles[t], out.tiles[t], parent, marks); });
    lap(out.timings.boundary);

    // 2. Bounds between parts.
    set_bounds<Method>(c);
    lap(out.timings.quantiles);

    // 3. Parts of the nodes and components within parts, then the rounds.
    assign_parts(c);
    lap(out.timings.assign);
    bisect(c);
    lap(out.timings.bisection);

    // 4. Gather.
    gather_parts(c);
    lap(out.timings.gather);
}

}  // namespace detail

// Partitions the graph of `image` into k parts (1 <= k <= 65536), given the
// max-trees of its tiles (from compute_tile_maxtrees). `out` may be reused
// between calls to avoid allocations. Its values, as the tiles', are in
// pixel_code_t<T> (common/image.hpp). Method: how the bounds between parts
// are chosen (step 2), fixed at compile time so that only one is built.
template <QuantileMethod Method = QuantileMethod::Histogram, class T, class Index>
void partition_graph(ImageView<T> image, const std::vector<TileMaxTree<pixel_code_t<T>>>& tiles, Connectivity conn,
                     unsigned k, PartitionedGraph<pixel_code_t<T>, Index>& out,
                     const numa::Topology& topology = *numa::Topology::system()) {
    detail::partition_pixels<Method>(detail::pixel_view(image), tiles, conn, k, out, topology);
}

}  // namespace pmt
