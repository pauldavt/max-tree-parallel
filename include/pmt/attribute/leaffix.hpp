#pragma once

// Leaffix (bottom-up tree scan): attributes of every node's subtree, such as
// the area of every max-tree node.
//
//   attr[v] = w(v) + sum of attr[c] over the children c of v, for every v
//
// with `+` given as plus(a, b), which must be associative. It need not be
// commutative: a is always the part nearer the root (a node's partial
// attribute, b one of its descendants'), but the children of a node are
// added in any order, so the result must not depend on that order
// (leaffix combines nodes in another order than leaffix_sequential, so a
// floating-point sum can differ in its last bits; the order is fixed, so
// leaffix gives the same result on every run). The forest is given by its
// edges, sort_edges(parent) (edges.hpp, parent[v] == v for a root), where a
// root's self-loop marks it as a root: leaffix needs no parents.
//
// leaffix_sequential (tests/support/sequential_scans.hpp, the reference): one
// pass over the nodes in reverse `order` (every node after its parent).
//
// leaffix: parallel tree contraction (contraction.hpp), which needs no order
// but the edges sorted by parent (sort_edges in edges.hpp, a separate step). A walk
// from an anchor a down a chain of non-anchor nodes:
//    - ends at a leaf: the chain is folded into the leaf bottom-up (each
//      walked node adds the attributes of the walked nodes below it, and a
//      the whole chain's); the leaf and the chain are done.
//    - ends at another node c: the chain is spliced out: each walked node
//      adds the walked nodes below it, a adds the whole chain, and a's edge
//      now points to c; each walked node's state (child_) is c.
// The round's select moves each spliced node s to the round's removed list,
// as its last edge rewritten to (s, c). Then, in reverse round order, s adds
// the final attribute of c (removed in a later round, or never).
//
// Files: this one, contraction.hpp (the contraction), edges.hpp (the edge
// sort), rounds.hpp (hash), pmt/parallel/select_move_blocks.hpp (the
// round's select).

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "pmt/attribute/contraction.hpp"
#include "pmt/common/restrict.hpp"
#include "pmt/parallel/numa.hpp"

namespace pmt {

namespace detail {

// The nodes of one walk: in place up to 256 (walks are short: a few nodes
// on average), then on the heap.
template <class Index>
class WalkStack {
public:
    void push(Index v) {
        if (size_ < local_.size()) local_[size_] = v;
        else heap_.push_back(v);
        ++size_;
    }
    Index pop() {
        --size_;
        if (size_ < local_.size()) return local_[size_];
        const Index v = heap_.back();
        heap_.pop_back();
        return v;
    }
    bool empty() const { return size_ == 0; }

private:
    std::array<Index, 256> local_;
    std::vector<Index> heap_;
    std::size_t size_ = 0;
};

// The walk of leaffix (contraction.hpp, walk(i)): records the walked chain,
// then folds or splices it from the bottom up (those nodes were just visited,
// so they are in cache).
template <class Index, class Attr, class Plus>
struct LeaffixWalk {
    TreeContraction<Index>& tc;
    std::span<Attr> attrs;
    Plus& plus;

    bool operator()(Index i, TreeEdge<Index>* PMT_RESTRICT edges, Index* PMT_RESTRICT child) const {
        return walk(i, edges, child, attrs.data());
    }

    bool walk(Index i, TreeEdge<Index>* PMT_RESTRICT edges, Index* PMT_RESTRICT child,
              Attr* PMT_RESTRICT attr) const {
        WalkStack<Index> stack;  // on the stack (heap only past 256 nodes)
        const Index a = edges[i].a;
        Index current = edges[i].b;
        while (tc.is_walked(child, current)) {
            stack.push(current);
            current = child[current];
        }
        return end(stack, i, a, current, edges, child, attr);
    }

    // The walk of edge i = (a, ...) stopped at current, the chain on the
    // stack: folds it into a leaf (true: the edge goes) or splices it out.
    bool end(WalkStack<Index>& stack, Index i, Index a, Index current, TreeEdge<Index>* PMT_RESTRICT edges,
             Index* PMT_RESTRICT child, Attr* PMT_RESTRICT attr) const {
        if (tc.is_leaf(child, current)) {
            Index below = current;
            while (!stack.empty()) {  // fold the chain into the leaf, bottom-up
                const Index v = stack.pop();
                child[v] = v;
                attr[v] = plus(attr[v], attr[below]);
                below = v;
            }
            attr[a] = plus(attr[a], attr[below]);
            return true;
        }
        if (stack.empty()) return false;
        Index below = stack.pop();  // its child is already `current`
        while (!stack.empty()) {
            const Index v = stack.pop();
            child[v] = current;  // where the walk past v stopped
            attr[v] = plus(attr[v], attr[below]);
            below = v;
        }
        attr[a] = plus(attr[a], attr[below]);
        edges[i].b = current;
        return false;
    }
};

// The end of leaffix, for the spliced nodes [first, last) of one round (as
// their edges, (s, where its walk stopped)): s adds that node's final
// attribute. PMT_RESTRICT: the stores to attr cannot change the list or the
// edges, so the compiler may load the next entries early.
template <class Index, class Attr, class Plus>
void leaffix_finish(const Index* PMT_RESTRICT first, const Index* PMT_RESTRICT last,
                    const TreeEdge<Index>* PMT_RESTRICT edges, Attr* PMT_RESTRICT attr, Plus& plus) {
    for (; first != last; ++first) {
        const TreeEdge<Index> e = edges[*first];
        attr[e.a] = plus(attr[e.a], attr[e.b]);
    }
}

}  // namespace detail

// attr[v] = w(v) + the attributes of v's children, in parallel (see the top
// of this file), for the n = attr.size() nodes. Index must be unsigned and
// hold n. edges: sort_edges(parent) (edges.hpp, n edges), which several
// calls on the same tree can share; it is copied, not changed. workspace:
// buffers kept for later calls (ScanWorkspace, contraction.hpp), or null.
template <class Index, class Attr, class W, class Plus>
void leaffix(std::span<const TreeEdge<Index>> edges, std::span<Attr> attr, W&& w, Plus&& plus,
             std::shared_ptr<const numa::Topology> topology = numa::Topology::system(),
             ScanWorkspace<Index>* workspace = nullptr) {
    static_assert(std::is_unsigned_v<Index>);
    const std::size_t n = attr.size();
    if (edges.size() != n) throw std::invalid_argument("leaffix: size mismatch (n edges from sort_edges)");
    if (n > std::numeric_limits<Index>::max()) throw std::invalid_argument("leaffix: too many nodes for Index");
    if (n == 0) return;
    detail::TreeContraction<Index> tc(n, edges, std::move(topology), workspace);
    tc.group_edges([&](Index v) { attr[v] = w(v); });
    const detail::LeaffixWalk<Index, Attr, std::remove_reference_t<Plus>> walk{
        tc, attr, plus};
    tc.run(walk, [&](Index e, Index& out) { return tc.leaffix_flag(e, out); });
    const TreeEdge<Index>* sp = tc.edges_.data();  // the spliced nodes' edges: (s, where its walk stopped)
    tc.finish([&](const Index* first, const Index* last) {
        detail::leaffix_finish(first, last, sp, attr.data(), plus);
    });
}

}  // namespace pmt
