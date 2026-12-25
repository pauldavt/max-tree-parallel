#pragma once

// The simple, sequential tree scans: the references for leaffix
// (attribute/leaffix.hpp) and rootfix (attribute/rootfix.hpp),
// and their baselines in attribute_bench. Each is one pass over the nodes in
// an order with every node after its parent, as a max-tree algorithm usually
// gives (MaxTree::order of a tile).

#include <cstddef>
#include <span>
#include <stdexcept>

namespace pmt {

// attr[v] = w(v) + the attributes of v's children, visiting nodes in reverse
// `order` (every node must come after its parent).
template <class Index, class Attr, class W, class Plus>
void leaffix_sequential(std::span<const Index> parent, std::span<const Index> order, std::span<Attr> attr,
                        W&& w, Plus&& plus) {
    const std::size_t n = parent.size();
    if (order.size() != n || attr.size() != n) throw std::invalid_argument("leaffix_sequential: size mismatch");
    for (std::size_t v = 0; v < n; ++v) attr[v] = w(static_cast<Index>(v));
    for (std::size_t i = n; i-- > 0;) {
        const Index v = order[i], p = parent[v];
        if (p != v) attr[p] = plus(attr[p], attr[v]);
    }
}

// attr[v] = attr[parent[v]] + w(v), visiting nodes in `order` (every node must
// come after its parent).
template <class Index, class Attr, class W, class Plus>
void rootfix_sequential(std::span<const Index> parent, std::span<const Index> order, std::span<Attr> attr,
                        W&& w, Plus&& plus) {
    const std::size_t n = parent.size();
    if (order.size() != n || attr.size() != n) throw std::invalid_argument("rootfix_sequential: size mismatch");
    for (const Index v : order) {
        const Index p = parent[v];
        attr[v] = p == v ? w(v) : plus(attr[p], w(v));
    }
}

}  // namespace pmt
