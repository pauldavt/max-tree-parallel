#pragma once

// Max-tree of a tile: the result type.

#include <vector>

namespace pmt {

// Result for one tile (compute_maxtree): the injective max-tree, every pixel
// its own node, the max-tree of the image made injective by ordering pixels
// by (value, index). Indices are linear indices within the tile.
//   parent[p]: the parent of p; the root points to itself.
//   order:     pixels sorted by (value, index); order[0] is the root. Every
//              pixel comes after its parent.
template <class Index>
struct MaxTree {
    std::vector<Index> parent;
    std::vector<Index> order;

    [[nodiscard]] Index root() const { return order.front(); }
};

}  // namespace pmt
