#pragma once

// Output of partition_graph: pixel parents and the graph of each part.

#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

#include "pmt/common/buffer.hpp"
#include "pmt/common/sort_key.hpp"

namespace pmt {

// Edge between nodes a and b (pixel indices, or node numbers within a part),
// with key(a) < key(b).
template <class Index>
struct BasicEdge {
    Index a, b;
    friend bool operator==(const BasicEdge&, const BasicEdge&) = default;
};

// Output of partition_graph, and the buffers it reuses between calls. Index:
// the type of pixel indices, std::uint32_t or std::uint64_t; the image must
// have fewer than its maximum pixels.
template <class T, class Index = std::uint32_t>
struct PartitionedGraph {
    static_assert(std::is_integral_v<Index> && std::is_unsigned_v<Index> && sizeof(Index) >= 4,
                  "PartitionedGraph: unsigned indices of at least 32 bits");
    using Edge = BasicEdge<Index>;
    unsigned k = 0;                       // number of parts
    Buffer<Index> parent;                 // per pixel; self if not (yet) known
    // Sort key of the values (detail::sort_key: an unsigned integer in the
    // order of the values, also for floating-point and signed values).
    using ValueKey = decltype(detail::sort_key(T{}));
    // k - 1 bounds, as (value key, index): part p holds the nodes x with
    // (sort_key(value(x)), x) in [bound p-1, bound p).
    std::vector<ValueKey> bound_key;
    std::vector<Index> bound_index;
    // The graph of each part, its nodes numbered 0, 1, ... within the part.
    // Part p has nodes [node_offsets[p], node_offsets[p+1]) of `nodes` (pixel
    // indices), and edges [offsets[p], offsets[p+1]) of `edges` (in node
    // numbers of the part) and of `edge_values` (value of the edge's lower
    // endpoint a). node_parent: the node's own number, or kFixed if the
    // node's parent, in another part, is known (in `parent`).
    static constexpr Index kFixed = std::numeric_limits<Index>::max();
    std::vector<std::size_t> offsets;
    Buffer<Edge> edges;
    Buffer<T> edge_values;
    std::vector<std::size_t> node_offsets;
    // QuantileMethod::Sample: c in c k log2(k) samples. The largest part's
    // excess shrinks as 1 / sqrt(c), about independently of k: on 4 MP noise
    // (quantile_bench), c = 64 gives up to 1.22 times the mean part, 256 up
    // to 1.12, 1024 up to 1.06 (the histogram: 1.05).
    double sample_factor = 1024;
    Buffer<Index> nodes;
    Buffer<Index> node_parent;

    struct TileGraph {
        Buffer<Edge> edges;                 // local edges, then global edges; {x, x}: removed
        std::size_t n_local = 0;
        Buffer<Index> nodes;                // the tile's boundary tree (graph nodes), in key order
        Buffer<T> node_values;                       // value of each node
        Buffer<std::uint32_t> local_positions;       // per local edge: pos(a) | pos(b) << 16 in nodes
        std::vector<std::uint16_t> face_positions;   // endpoints of glue (global) edges, as positions in nodes
        std::vector<T> global_values;                // per global edge: value(a), value(b)
        // Scratch for the bisection, with parts of edges packed as
        // part(a) | part(b) << 16: parts of the nodes and of the edges, the
        // edges between parts ({x, x}: removed), the roots of the components
        // within parts, and the cross edges from the lower to the upper half.
        Buffer<std::uint16_t> node_parts;
        Buffer<std::uint32_t> edge_parts;
        std::vector<Edge> cross;
        std::vector<std::uint32_t> cross_parts;
        std::vector<Index> comp_roots;
        std::vector<std::uint16_t> comp_root_parts;
        std::vector<std::uint32_t> crossing;  // positions in `cross`
        std::vector<std::size_t> part_count, node_count;  // per part: edges, nodes
        Buffer<Index> node_number;                         // per node: number within its part
    };
    std::vector<TileGraph> tiles;
    Buffer<Index> comp;  // scratch: union-find, components within parts
    Buffer<std::uint64_t> glue_marks;  // scratch: one bit per pixel, endpoints of kept glue edges
    Buffer<Index> root;  // scratch: union-find, components of a round

    // Wall time of the steps of the last call, in milliseconds.
    struct Timings {
        double boundary = 0, quantiles = 0, assign = 0, bisection = 0, gather = 0;
        // Parts of gather: edges per part and tile, offsets (with the
        // allocation of the parts' graphs), node numbers, edges written.
        double gather_count = 0, gather_offsets = 0, gather_number = 0, gather_write = 0;
    } timings;

    [[nodiscard]] std::size_t n_edges() const { return edges.size(); }
};

// How partition_graph chooses the k - 1 bounds between parts. Both take
// quantiles of the keys of the edges' lower endpoints.
enum class QuantileMethod {
    Sample,     // c k log2(k) random edges, sorted (c: PartitionedGraph::sample_factor)
    Histogram,  // the default: exact to 2% of a part, by parallel radix
                // select; bounds fall between values where that is within the 2%
};

}  // namespace pmt
