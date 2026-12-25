#pragma once

// The direct filter (pmt/filter/direct.hpp) as a rootfix (rootfix.hpp)
// specialized for its w and plus:
//
//   w(x)       = f(x) if m(x), else lowest (the lowest value of T)
//   plus(a, b) = max(a, b)
//
// with the same result as direct_filter on a max-tree: every node takes f of
// its nearest ancestor-or-self x with m(x). On a max-tree f never decreases
// from a node down to its descendants, so a node x with m(x) has its result,
// f(x), from the start (no w above it is larger): it needs no scan. Only the
// other nodes do, and each of them takes the result of the nearest kept node
// above it. Both versions below write out = f at the kept nodes first, then
// contract (contraction.hpp) a forest of the other nodes in which every root
// already holds its result, so the walks carry no values (they only leave
// their anchor as each walked node's head, DirectWalk) and the end copies the
// head's result, round by round from the last, then at the original leaves.
//
// rootfix_direct (any m): every edge is grouped. A kept node is a root of the
// forest (the contraction's IsRoot): an anchor, never walked into, done once
// its children are gone; a walk that reaches one cuts it off (the edge goes).
// The kept nodes leave the contraction in the first rounds.
//
// rootfix_direct_increasing (m increasing: closed under taking parents, as
// area >= lambda is on a max-tree): the kept nodes form the top of every tree
// and the other nodes subtrees below them, so only those subtrees are
// contracted. group_edges keeps the edges of the parents without m (all of
// their children lack m too) and drops the kept parents' groups; a child c
// without m of a kept parent p is a root of the forest (a byte per node, set
// in the same pass) with out[c] = f(p). With few nodes without m (a small
// lambda) the contraction has almost nothing to do.
//
// m should hold at every root (a node with no such ancestor gets lowest),
// as for direct_filter. m is called once per node.

#include <bit>
#include <cstddef>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "pmt/attribute/contraction.hpp"
#include "pmt/attribute/edges.hpp"
#include "pmt/common/buffer.hpp"
#include "pmt/common/restrict.hpp"
#include "pmt/parallel/numa.hpp"

namespace pmt {

namespace detail {

// The lowest value of T: -infinity for floating-point types, else
// std::numeric_limits<T>::lowest() (as direct_filter).
template <class T>
inline constexpr T direct_lowest =
    std::numeric_limits<T>::has_infinity ? -std::numeric_limits<T>::infinity() : std::numeric_limits<T>::lowest();

// The roots of the forest: a byte per node (the contraction's IsRoot).
template <class Index>
struct ByteRoots {
    const unsigned char* flag;
    bool operator()(Index v) const { return flag[v] != 0; }
};

// No node is cut off (rootfix_direct_increasing: the forest holds no kept
// node but its roots).
template <class Index>
struct CutNone {
    bool operator()(Index) const { return false; }
};

// The walk of the direct filter (contraction.hpp, walk(i)): rootfix's walk
// without values, leaving the anchor as each walked node's head (child_). A
// walk that ends at a leaf removes it too, and one that reaches a node with
// cut(v) (a kept node, a root of its own) stops above it: in both the edge
// goes.
template <class Index, class IsRoot, class Cut>
struct DirectWalk {
    TreeContraction<Index, IsRoot>& tc;
    Cut cut;

    bool operator()(Index i, TreeEdge<Index>* PMT_RESTRICT edges, Index* PMT_RESTRICT child) const {
        const Index head = edges[i].a;
        Index current = edges[i].b;
        while (true) {
            if (cut(current)) return true;
            if (!tc.is_walked(child, current)) break;
            const Index next = child[current];
            child[current] = head;
            current = next;
        }
        if (tc.is_leaf(child, current)) {
            child[current] = head;
            return true;
        }
        edges[i].b = current;
        return false;
    }
};

// The end, for the nodes [first, last) removed in one round: the head's
// result (final: the head is removed in a later round, or a root).
template <class Index, class T>
void direct_finish(const Index* PMT_RESTRICT first, const Index* PMT_RESTRICT last, const Index* PMT_RESTRICT head,
                   T* PMT_RESTRICT out) {
    for (; first != last; ++first) {
        const Index v = *first;
        out[v] = out[head[v]];
    }
}

// The pass over the nodes [b, e): an original leaf still at lowest takes its
// head's result. Every other node is final (a root, a kept node, or one the
// finish set: it equals its head's result), so it is not written (no race
// with a leaf reading it as its head).
template <class Index, class T>
void direct_leaves(Index b, Index e, const Index* PMT_RESTRICT head, T* PMT_RESTRICT out, T lowest) {
    for (Index v = b; v != e; ++v) {
        if (out[v] != lowest) continue;
        const Index h = head[v];
        if (h == v) continue;  // a root, or a node the contraction never reached
        const T x = out[h];
        if (x != lowest) out[v] = x;
    }
}

// The rounds and the end, shared by both versions.
template <class Index, class IsRoot, class Cut, class T>
void direct_contract(TreeContraction<Index, IsRoot>& tc, Cut cut, T* out, T lowest) {
    const DirectWalk<Index, IsRoot, Cut> walk{tc, cut};
    tc.run(walk, [&](Index e, Index& v) { return tc.rootfix_flag(e, v); });
    const Index* head = tc.child_.data();
    tc.finish([&](const Index* first, const Index* last) { direct_finish(first, last, head, out); });
    tc.for_node_ranges([&](Index b, Index e) { direct_leaves(b, e, head, out, lowest); });
}

template <class T, class Index>
void direct_check(std::span<const T> f, std::span<const TreeEdge<Index>> edges, std::span<T> out, const char* what) {
    static_assert(std::is_unsigned_v<Index>);
    const std::size_t n = out.size();
    if (f.size() != n || edges.size() != n) throw std::invalid_argument(std::string(what) + ": size mismatch");
    if (n > std::numeric_limits<Index>::max())
        throw std::invalid_argument(std::string(what) + ": too many nodes for Index");
}

// rootfix_direct with `lowest` the marker of a node without a kept
// ancestor-or-self: the values are only copied and compared with it, so a
// signed type runs as its unsigned type with the marker's bits.
template <class T, class Index, class M>
void rootfix_direct_impl(std::span<const T> f, std::span<const TreeEdge<Index>> edges, M&& m, std::span<T> out,
                         T lowest, std::shared_ptr<const numa::Topology> topology, ScanWorkspace<Index>* workspace) {
    direct_check(f, edges, out, "rootfix_direct");
    const std::size_t n = out.size();
    if (n == 0) return;
    T* o = out.data();
    Buffer<unsigned char> kept(n);
    unsigned char* k = kept.data();
    using Roots = ByteRoots<Index>;
    TreeContraction<Index, Roots> tc(n, Roots{k}, edges, std::move(topology), workspace);
    tc.group_edges([&](Index v) {
        const bool kv = m(v);
        k[v] = kv ? 1 : 0;
        o[v] = kv ? f[v] : lowest;
    });
    direct_contract(tc, Roots{k}, o, lowest);
}

template <class T, class Index, class M>
void rootfix_direct_increasing_impl(std::span<const T> f, std::span<const TreeEdge<Index>> edges, M&& m,
                                    std::span<T> out, T lowest, std::shared_ptr<const numa::Topology> topology,
                                    ScanWorkspace<Index>* workspace) {
    direct_check(f, edges, out, "rootfix_direct_increasing");
    const std::size_t n = out.size();
    if (n == 0) return;
    T* o = out.data();
    Buffer<unsigned char> kept(n), root(n);
    unsigned char* k = kept.data();
    unsigned char* r = root.data();
    using Roots = ByteRoots<Index>;
    TreeContraction<Index, Roots> tc(n, Roots{r}, edges, std::move(topology), workspace);
    tc.group_edges(
        [&](Index v) {
            const bool kv = m(v);
            k[v] = kv ? 1 : 0;
            o[v] = kv ? f[v] : lowest;
        },
        // Called once per edge (p, c), after every node's init: the group of
        // a parent without m is kept (a root of the tree without m keeps its
        // self-loop); a child without m of a kept parent becomes a root with
        // the parent's result. root is read only for the nodes of kept groups'
        // parents, each a child of exactly one edge.
        [&](const TreeEdge<Index>& e) {
            if (!k[e.a]) {
                r[e.b] = 0;
                return true;
            }
            if (!k[e.b]) {
                o[e.b] = o[e.a];
                r[e.b] = 1;
            }
            return false;
        });
    direct_contract(tc, CutNone<Index>{}, o, lowest);
}

// Calls impl(f, out, lowest) with the values of a signed type as its unsigned
// type (they may alias), so both share one instance.
template <class T, class Impl>
void direct_as_code(std::span<const T> f, std::span<T> out, Impl&& impl) {
    if constexpr (std::is_integral_v<T> && std::is_signed_v<T>) {
        using U = std::make_unsigned_t<T>;
        impl(std::span<const U>(reinterpret_cast<const U*>(f.data()), f.size()),
             std::span<U>(reinterpret_cast<U*>(out.data()), out.size()), std::bit_cast<U>(direct_lowest<T>));
    } else {
        impl(f, out, direct_lowest<T>);
    }
}

}  // namespace detail

// out = the direct filter of f with criterion m(x) -> bool, any m: every node
// takes f of its nearest ancestor-or-self x with m(x) (see the top of this
// file). The same arguments and result as direct_filter
// (pmt/filter/direct.hpp): f and out have one element per node, out may not
// alias f; edges: sort_edges(parent) (edges.hpp) of f's max-tree; Index must
// be unsigned and hold n. workspace: buffers kept for later calls
// (ScanWorkspace, contraction.hpp), or null.
template <class T, class Index, class M>
void rootfix_direct(std::span<const T> f, std::span<const TreeEdge<Index>> edges, M&& m, std::span<T> out,
                    std::shared_ptr<const numa::Topology> topology = numa::Topology::system(),
                    ScanWorkspace<Index>* workspace = nullptr) {
    detail::direct_as_code(f, out, [&]<class U>(std::span<const U> fu, std::span<U> ou, U lowest) {
        detail::rootfix_direct_impl<U, Index>(fu, edges, m, ou, lowest, std::move(topology), workspace);
    });
}

// The same for an increasing m (closed under taking parents: m(v) implies
// m(parent(v)), as area >= lambda on a max-tree; see the top of this file).
// The result is wrong if m is not increasing.
template <class T, class Index, class M>
void rootfix_direct_increasing(std::span<const T> f, std::span<const TreeEdge<Index>> edges, M&& m, std::span<T> out,
                               std::shared_ptr<const numa::Topology> topology = numa::Topology::system(),
                               ScanWorkspace<Index>* workspace = nullptr) {
    detail::direct_as_code(f, out, [&]<class U>(std::span<const U> fu, std::span<U> ou, U lowest) {
        detail::rootfix_direct_increasing_impl<U, Index>(fu, edges, m, ou, lowest, std::move(topology), workspace);
    });
}

}  // namespace pmt
