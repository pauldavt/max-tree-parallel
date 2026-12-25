#pragma once

// Union by rank of the part max-trees, on one 64-bit word per node (see
// part_maxtrees.hpp).

#include <cassert>
#include <cstdint>

namespace pmt {

namespace detail {

// Union-find word of a node: for a set root, kSetRoot | rank << kRankShift |
// the set's lowest node; otherwise the next node towards the set root. Nodes
// are numbers within a part, below 2^57; ranks are below 64 (see the top).
constexpr std::uint64_t kSetRoot = std::uint64_t{1} << 63;
constexpr int kRankShift = 57;
constexpr std::uint64_t kNodeMask = (std::uint64_t{1} << kRankShift) - 1;
constexpr std::uint64_t kRankMask = 0x3F;

template <class Index>
Index find_set(Index x, std::uint64_t* set) {
    Index r = x;
    std::uint64_t w;
    while (!((w = set[r]) & kSetRoot)) r = static_cast<Index>(w);
    while (x != r) {  // path compression
        const auto next = static_cast<Index>(set[x]);
        set[x] = r;
        x = next;
    }
    return r;
}

// Step 2 for edge (a, b) of a part (node numbers within the part).
// parent[x] == x: x has no parent yet; parent[x] == fixed: partition_graph
// fixed x's parent, already in image_parent[nodes[x]] (a pixel of a lower
// part). b's set hangs below a itself, not below the lowest node of a's set:
// a gets at most one child per edge (a, ...), so the in-degree stays bounded
// by the connectivity and the tree is an injective max-tree (as Berger et
// al., one pixel at a time) even among pixels of equal value. If lb's parent
// is fixed, la takes that parent over (both have value(a); la has none: a
// component has at most one fixed node) and lb still hangs below a. The
// merged set's lowest node is la.
template <class Index>
void union_edge(Index a, Index b, std::uint64_t* set, Index* parent, Index fixed, const Index* nodes,
                Index* image_parent) {
    const Index sa = find_set(a, set), sb = find_set(b, set);
    if (sa == sb) return;
    const std::uint64_t wa = set[sa], wb = set[sb];
    const auto la = static_cast<Index>(wa & kNodeMask), lb = static_cast<Index>(wb & kNodeMask);
    if (parent[lb] == fixed) {
        assert(parent[la] == la);
        parent[la] = fixed;
        image_parent[nodes[la]] = image_parent[nodes[lb]];
    }
    parent[lb] = a;
    const Index lowest = la;
    const std::uint64_t ra = wa >> kRankShift & kRankMask, rb = wb >> kRankShift & kRankMask;
    if (ra < rb) {
        set[sa] = sb;
        set[sb] = (wb & ~kNodeMask) | lowest;
    } else {
        assert(ra < kRankMask);  // a root of rank r has at least 2^r nodes
        set[sb] = sa;
        set[sa] = kSetRoot | (ra + (ra == rb)) << kRankShift | lowest;
    }
}

}  // namespace detail

}  // namespace pmt
