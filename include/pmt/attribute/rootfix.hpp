#pragma once

// Rootfix (top-down tree scan): attributes of every node's path from its
// root, such as the depth of every node or the sum of values on the path.
//
//   attr[r] = w(r) for a root r (parent[r] == r)
//   attr[v] = attr[parent[v]] + w(v) otherwise
//
// with `+` given as plus(a, b), which must be associative; it need not be
// commutative (a is always the part nearer the root, as in leaffix). The forest is given by
// its edges, sort_edges(parent) (edges.hpp), where a root's self-loop marks
// it as a root: rootfix needs no parents.
//
// rootfix_sequential (tests/support/sequential_scans.hpp, the reference):
// one pass over the nodes in `order` (every node after its parent).
//
// rootfix: parallel tree contraction, the same as leaffix (contraction.hpp, on the edges
// from sort_edges in edges.hpp) with the attributes flowing down instead of
// up. Every node v holds its attribute relative to the node above it:
// attr[v] = w(v) at first, and always R(v) = R(above) + attr[v], where R is
// the result. A walk from an anchor a down a chain of non-anchor nodes x1,
// ..., xk (top to bottom) prefixes them top-down, without a stack: attr[xj] =
// attr[x1] + ... + attr[xj], now relative to a, and each xj's state
// (child_) becomes its head a. The node c ending the chain is prefixed with
// the whole chain and hangs from a; if c is a leaf, it is removed too
// (child_[c] = a). A node whose children are all gone becomes a leaf that
// waits, active, until its own head removes it. The round's select moves the
// nodes removed in that round, other than original leaves, to the round's
// removed list; in reverse round order, R(v) = R(head) + attr[v] (the head
// is removed in a later round, or is a root: R = w). The original leaves,
// nobody's head, are finished last, in one pass over all nodes.
//
// Files: this one, contraction.hpp (the contraction), edges.hpp (the edge
// sort), rounds.hpp (hash), pmt/parallel/select_move_blocks.hpp (the
// round's select).

#include <cstddef>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <type_traits>

#include "pmt/attribute/contraction.hpp"
#include "pmt/common/restrict.hpp"
#include "pmt/parallel/numa.hpp"

namespace pmt {

namespace detail {

// The walk of rootfix (contraction.hpp, walk(i)): prefixes the
// chain from the anchor a down, leaving a as each walked node's head (in
// child_, read before it is overwritten). The walk ends at a leaf (removed
// too: the edge goes) or at a node that now hangs from a.
template <class Index, class Attr, class Plus>
struct RootfixWalk {
    TreeContraction<Index>& tc;
    std::span<Attr> attrs;
    Plus& plus;

    bool operator()(Index i, TreeEdge<Index>* PMT_RESTRICT edges, Index* PMT_RESTRICT child) const {
        return walk(i, edges, child, attrs.data());
    }

    bool walk(Index i, TreeEdge<Index>* PMT_RESTRICT edges, Index* PMT_RESTRICT child,
              Attr* PMT_RESTRICT attr) const {
        const Index head = edges[i].a;
        Index current = edges[i].b;
        if (tc.is_walked(child, current)) {
            Attr prefix = attr[current];  // x1 keeps its attribute: relative to the head already
            Index next = child[current];
            child[current] = head;
            current = next;
            while (tc.is_walked(child, current)) {
                prefix = plus(prefix, attr[current]);
                attr[current] = prefix;
                next = child[current];
                child[current] = head;
                current = next;
            }
            attr[current] = plus(prefix, attr[current]);  // current (a leaf or an anchor) now hangs from a
        }
        if (tc.is_leaf(child, current)) {
            child[current] = head;
            return true;
        }
        edges[i].b = current;
        return false;
    }
};

// The end of rootfix, for the nodes [first, last) removed in one round:
// R(v) = R(head) + attr[v], and v marks itself done (head[v] = v).
// PMT_RESTRICT: the stores to attr and head cannot change the list.
template <class Index, class Attr, class Plus>
void rootfix_finish(const Index* PMT_RESTRICT first, const Index* PMT_RESTRICT last, Index* PMT_RESTRICT head,
                    Attr* PMT_RESTRICT attr, Plus& plus) {
    for (; first != last; ++first) {
        const Index v = *first;
        attr[v] = plus(attr[head[v]], attr[v]);
        head[v] = v;  // done: skipped by the pass over the leaves
    }
}

// The pass over the nodes [b, e): the original leaves still hold their head.
template <class Index, class Attr, class Plus>
void rootfix_leaves(Index b, Index e, const Index* PMT_RESTRICT head, Attr* PMT_RESTRICT attr, Plus& plus) {
    for (Index v = b; v != e; ++v) {
        const Index h = head[v];
        if (h != v) attr[v] = plus(attr[h], attr[v]);
    }
}

}  // namespace detail

// attr[v] = attr[parent[v]] + w(v), in parallel (see the top of this file).
// For the n = attr.size() nodes; Index must be unsigned and hold n.
// edges: sort_edges(parent) (edges.hpp, n edges), which several calls on the
// same tree can share; it is copied, not changed. workspace: buffers kept
// for later calls (ScanWorkspace, contraction.hpp), or null.
template <class Index, class Attr, class W, class Plus>
void rootfix(std::span<const TreeEdge<Index>> edges, std::span<Attr> attr, W&& w, Plus&& plus,
             std::shared_ptr<const numa::Topology> topology = numa::Topology::system(),
             ScanWorkspace<Index>* workspace = nullptr) {
    static_assert(std::is_unsigned_v<Index>);
    const std::size_t n = attr.size();
    if (edges.size() != n) throw std::invalid_argument("rootfix: size mismatch (n edges from sort_edges)");
    if (n > std::numeric_limits<Index>::max()) throw std::invalid_argument("rootfix: too many nodes for Index");
    if (n == 0) return;
    detail::TreeContraction<Index> tc(n, edges, std::move(topology), workspace);
    tc.group_edges([&](Index v) { attr[v] = w(v); });
    const detail::RootfixWalk<Index, Attr, std::remove_reference_t<Plus>> walk{
        tc, attr, plus};
    tc.run(walk, [&](Index e, Index& out) { return tc.rootfix_flag(e, out); });
    Index* head = tc.child_.data();
    tc.finish([&](const Index* first, const Index* last) {
        detail::rootfix_finish(first, last, head, attr.data(), plus);
    });
    // The original leaves (their heads are final now); every other node holds
    // itself.
    tc.for_node_ranges([&](Index b, Index e) { detail::rootfix_leaves(b, e, head, attr.data(), plus); });
}

}  // namespace pmt
