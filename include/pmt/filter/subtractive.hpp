#pragma once

// Subtractive filter on a max-tree, as a rootfix (attribute/rootfix.hpp):
// every node v that fails the criterion m lowers its whole subtree by its
// contrast f(v) - f(parent(v)), so that its descendants keep their contrast
// to each other.
//
//   w(v)       = f(v) - f(parent(v)) if m(v), else 0; w(root) = f(root)
//   plus(a, b) = a + b
//   out(v)     = sum of w over the path from v's root to v
//              = f(v) - sum over failing v' on the path of (f(v') - f(parent(v')))
//
// Only a pixel whose parent is lower has a contrast, and its subtree is the
// connected component of the upper level set at f(v) that contains it, so
// the result does not depend on how pixels of equal value are linked. The
// root keeps its value; out(x) >= f(root) always. m need not be increasing.
//
// Integers are summed in the unsigned type of their width: a signed contrast
// can overflow T (127 - (-128) in int8), but the sums are exact modulo
// 2^bits and the result, at least f(root), fits in T.

#include <cstddef>
#include <memory>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "pmt/attribute/contraction.hpp"
#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/rootfix.hpp"
#include "pmt/parallel/numa.hpp"

namespace pmt {

// out = the subtractive filter of f with criterion m(v) -> bool (see the top
// of this file). f, parent and out have one element per node; out may not
// alias f. edges: sort_edges(parent) (attribute/edges.hpp); Index must be
// unsigned and hold n. workspace: buffers kept for later calls
// (ScanWorkspace, attribute/contraction.hpp), or null.
template <class T, class Index, class M>
void subtractive_filter(std::span<const T> f, std::span<const Index> parent,
                        std::span<const TreeEdge<Index>> edges, M&& m, std::span<T> out,
                        std::shared_ptr<const numa::Topology> topology = numa::Topology::system(),
                        ScanWorkspace<Index>* workspace = nullptr) {
    static_assert(std::is_integral_v<T> || std::is_floating_point_v<T>);
    static_assert(std::is_unsigned_v<Index>);
    if constexpr (std::is_integral_v<T> && std::is_signed_v<T>) {
        // A signed type runs as its unsigned type (they may alias): the same
        // sums modulo 2^bits, and one instance for both.
        using U = std::make_unsigned_t<T>;
        subtractive_filter<U, Index>(std::span<const U>(reinterpret_cast<const U*>(f.data()), f.size()), parent,
                                     edges, std::forward<M>(m),
                                     std::span<U>(reinterpret_cast<U*>(out.data()), out.size()),
                                     std::move(topology), workspace);
    } else {
        const std::size_t n = f.size();
        if (parent.size() != n || edges.size() != n || out.size() != n)
            throw std::invalid_argument("subtractive_filter: size mismatch");
        if (n == 0) return;
        const auto w = [&](Index v) {
            const Index p = parent[v];
            if (p == v) return f[v];
            return m(v) ? static_cast<T>(f[v] - f[p]) : T{0};
        };
        rootfix<Index>(edges, out, w, [](T a, T b) { return static_cast<T>(a + b); }, std::move(topology),
                       workspace);
    }
}

}  // namespace pmt
