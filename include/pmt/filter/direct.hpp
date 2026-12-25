#pragma once

// Direct filter on a max-tree, as a rootfix: every node takes the value of
// its nearest ancestor-or-self x with m(x). direct_filter runs rootfix_direct
// and direct_filter_increasing (for an increasing m, such as area >= lambda)
// rootfix_direct_increasing (attribute/rootfix_direct.hpp), the rootfix
// specialized for this w and plus.
//
//   w(x)       = f(x) if m(x), else the lowest value of T
//   plus(a, b) = max(a, b)
//   out(v)     = max of w over the path from v's root to v
//
// On a max-tree a parent's value is at most its child's, so along the path
// the values never decrease: the maximum of w is f of the deepest node x
// with m(x) on the path, the nearest one to v. Pixels of equal value linked
// in a chain do not change it. m should hold at every root (a node with no
// such ancestor gets the lowest value of T); it need not be increasing.
//
// The lowest value of T: -infinity for floating-point types (below any
// finite value), else std::numeric_limits<T>::lowest().

#include <memory>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "pmt/attribute/contraction.hpp"
#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/rootfix_direct.hpp"
#include "pmt/parallel/numa.hpp"

namespace pmt {

// out = the direct filter of f with criterion m(x) -> bool (see the top of
// this file). f and out have one element per node, out may not alias f.
// edges: sort_edges(parent) (attribute/edges.hpp) of f's max-tree; Index
// must be unsigned and hold n. workspace: buffers kept for later calls
// (ScanWorkspace, attribute/contraction.hpp), or null.
template <class T, class Index, class M>
void direct_filter(std::span<const T> f, std::span<const TreeEdge<Index>> edges, M&& m, std::span<T> out,
                   std::shared_ptr<const numa::Topology> topology = numa::Topology::system(),
                   ScanWorkspace<Index>* workspace = nullptr) {
    static_assert(std::is_unsigned_v<Index>);
    if (out.size() != f.size()) throw std::invalid_argument("direct_filter: size mismatch");
    rootfix_direct<T, Index>(f, edges, std::forward<M>(m), out, std::move(topology), workspace);
}

// The same for an increasing m (closed under taking parents: m(v) implies
// m(parent(v)), as area >= lambda is on a max-tree): faster
// (rootfix_direct_increasing contracts only the nodes without m); the result
// is wrong if m is not increasing.
template <class T, class Index, class M>
void direct_filter_increasing(std::span<const T> f, std::span<const TreeEdge<Index>> edges, M&& m, std::span<T> out,
                              std::shared_ptr<const numa::Topology> topology = numa::Topology::system(),
                              ScanWorkspace<Index>* workspace = nullptr) {
    static_assert(std::is_unsigned_v<Index>);
    if (out.size() != f.size()) throw std::invalid_argument("direct_filter_increasing: size mismatch");
    rootfix_direct_increasing<T, Index>(f, edges, std::forward<M>(m), out, std::move(topology), workspace);
}

}  // namespace pmt
