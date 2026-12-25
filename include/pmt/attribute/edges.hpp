#pragma once

// The edges of a forest, grouped by parent: the input of leaffix
// (leaffix.hpp) and rootfix (rootfix.hpp), which need each node's children.
// Sort once and pass the same edges to any number of scans on the same tree.
//
// sort_edges: (parent[v], v) for every node v of a forest of n nodes, a
// root's own self-loop (r, r) included (it marks r as a root, so the scans
// need no parents; contraction.hpp), sorted by parent (stable: children in
// increasing order, a root's self-loop among them), with
// parallel_radix_sort (common/parallel_radix_sort.hpp), whose first pass
// reads the parents directly.
//
// Memory: the result (n edges, 8 bytes each for 32-bit indices) and, while
// sorting, a second buffer of the same size.

#include <algorithm>
#include <bit>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "pmt/common/buffer.hpp"
#include "pmt/common/parallel_radix_sort.hpp"
#include "pmt/parallel/numa.hpp"

namespace pmt {

template <class Index>
struct TreeEdge {
    Index a;  // parent
    Index b;  // child
};

// The edges (parent[v], v) of every v, a root's self-loop included, sorted by
// parent: n edges. Index must be unsigned and hold n (the scans use n as "no
// node").
template <class Index>
Buffer<TreeEdge<Index>> sort_edges(std::span<const Index> parent,
                                   const numa::Topology& topology = *numa::Topology::system()) {
    static_assert(std::is_unsigned_v<Index>);
    const std::size_t n = parent.size();
    if (n > std::numeric_limits<Index>::max()) throw std::invalid_argument("sort_edges: too many nodes for Index");
    Buffer<TreeEdge<Index>> sorted(n), other(n);
    if (n == 0) return sorted;
    const int bits = static_cast<int>(std::bit_width(n - 1));  // keys below n
    const Index* p = parent.data();
    auto source = [p](std::size_t begin, std::size_t end, auto&& emit) {
        for (std::size_t v = begin; v < end; ++v) emit(TreeEdge<Index>{p[v], static_cast<Index>(v)});
    };
    auto digit = [](const TreeEdge<Index>& e, int shift, int digit_bits) {
        return static_cast<std::size_t>((e.a >> shift) & ((Index{1} << digit_bits) - 1));
    };
    parallel_radix_sort(n, source, digit, bits, sorted.data(), other.data(), topology);
    return sorted;
}

}  // namespace pmt
