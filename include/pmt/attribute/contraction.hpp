#pragma once

// Tree contraction shared by leaffix (leaffix.hpp) and rootfix (rootfix.hpp).
// It changes the shape of the tree;
// what a walk does with the attributes, and what a removed node needs at the
// end, is the caller's (`walk`, and the flag of
// each round: leaffix_flag or rootfix_flag below).
//
// The forest: n nodes 0, ..., n - 1, one edge per node (sort_edges,
// edges.hpp), a root r's being the self-loop (r, r). The self-loop is never
// walked and never goes, so it stays in r's group: while r has children, r
// is a branch (two edges or more), and branches always start walks and stay
// active, so r is never walked or removed, with no check of its own. When
// only the self-loop is left, r is done (child_[r] = r). is_root (IsRoot)
// marks roots without self-loops: the roots of a sub-forest (group_edges'
// include) and nodes the walks cut off from their parents (rootfix_direct.hpp).
//
// 1. group_edges: copies the edges (parent, child) sorted by parent to a
//    working buffer the rounds rewrite. Each node is a leaf (no children), a
//    unary node (one child) or a branch (more): child_[v] = v, its child, or
//    none (n). In the same pass over the edges (Blocks::select_positions) it
//    builds the active set: one item per node with children, the position of
//    its last edge.
// 2. run: rounds, until the active set is empty. A random hash picks about 1
//    in 256 unary nodes as anchors; branches and the IsRoot nodes are anchors
//    too. Each round:
//    a. Blocks::parallel_for_blocks, per active item: an anchor walks each
//       child edge i down through non-anchor unary nodes (is_walked) with
//       the caller's walk(i): true if the edge goes (the walk ended at a
//       leaf that it removed, or the caller cut the edge), else the edge now points at where the walk
//       stopped. A branch walks its edges from its last one down and moves
//       the remaining ones to the end of its group as it goes (only b is
//       written, and a only inside the group, where nobody else reads); a
//       node with no edge left is marked (s, s), its group cut to that edge.
//    b. SelectMoveBlocks::iterate with the caller's flag: drops the
//       nodes that are done, keeps the active ones (a walked-past node's
//       state, child_, now holds what the walk left there) and moves the
//       nodes removed in this round to the round's list, contiguous after
//       the previous rounds' (removed_).
// 3. The removed nodes, round by round from the last (finish), in parallel
//    within a round: what a node removed in round r needs is removed in a
//    later round, or never.
//
// Every non-anchor unary node is walked by exactly one anchor (the nearest
// anchor above it), so writes never conflict. A round removes a constant
// fraction of the active nodes in expectation, as in random-mate list
// ranking.
//
// walk(i, edges, child) -> bool (leaffix.hpp, rootfix.hpp, rootfix_direct.hpp):
// the walk of edge i = (a, child) from the anchor a, through
// tc.is_walked(child, v) nodes, reading and rewriting child_ through `child`
// (both pointers PMT_RESTRICT, common/restrict.hpp); it returns true if the
// edge goes (it ended at a leaf and removed it, or stopped above an is_root
// node it cuts off), else sets edges[i].b to where it stopped (unchanged if
// it walked nothing).


#include <algorithm>
#include <chrono>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/rounds.hpp"
#include "pmt/common/buffer.hpp"
#include "pmt/common/restrict.hpp"
#include "pmt/parallel/blocks.hpp"
#include "pmt/parallel/select_move_blocks.hpp"
#include "pmt/parallel/numa.hpp"

namespace pmt {

// The large buffers of a tree contraction (leaffix, rootfix, the direct
// filter), kept from call to call when the caller passes one: its pages are
// then faulted in once, not in every call. One per thread of calls; any tree
// size (the buffers grow as needed).
template <class Index>
struct ScanWorkspace {
    Buffer<TreeEdge<Index>> edges;  // the working copy of the sorted edges
    Buffer<Index> child;            // per node: itself, its child or none (n)
    Buffer<Index> active_items;     // the active set
    Buffer<Index> removed;          // the nodes removed in the rounds, round after round

    // Wall time of the last call's phases, in milliseconds (a few clock
    // reads per round; for benchmarks).
    struct Timings {
        double group = 0;   // step 1: init, child, edge copy, active set
        double walks = 0;   // step 2a, all rounds
        double select = 0;  // step 2b, all rounds
        double finish = 0;  // step 3 (and rootfix's pass over the leaves)
        std::size_t rounds = 0;
    } timings;
};

namespace detail {
inline double ms_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}
}  // namespace detail

}  // namespace pmt

namespace pmt::detail {

// The roots of the forest of sort_edges: marked by their self-loops, so no
// node needs is_root.
template <class Index>
struct SelfLoopRoots {
    bool operator()(Index) const { return false; }
};

// IsRoot: is_root(v) for a node v with children among the edges kept by
// group_edges, if it has no self-loop. A sub-forest of the tree
// (group_edges' `include` drops the edges of some parents, the roots'
// self-loops among them) has roots without self-loops: is_root must say so.
// The same for a node whose edge from its parent a walk cuts (returns true
// without walking into it): it is a root from then on. An is_root node is
// never walked into.
template <class Index, class IsRoot = SelfLoopRoots<Index>>
class TreeContraction {
public:
    static constexpr int kHashBits = 8;  // 1 in 2^8 unary nodes is an anchor
    // The hash's words: the index type, or 32 bits for smaller ones (v < n <= max: v + 1 never wraps).
    using HashWord = std::conditional_t<(sizeof(Index) < sizeof(std::uint32_t)), std::uint32_t, Index>;
    using Select = SelectMoveBlocks<Index>;


    // n nodes; edges: sort_edges of their parents (n edges), not changed.
    // workspace: the buffers to use (kept by the caller for later calls), or
    // null for buffers of its own.
    TreeContraction(std::size_t n, std::span<const TreeEdge<Index>> edges,
                    std::shared_ptr<const numa::Topology> topology, ScanWorkspace<Index>* workspace = nullptr)
        requires std::same_as<IsRoot, SelfLoopRoots<Index>>
        : TreeContraction(n, SelfLoopRoots<Index>{}, edges, std::move(topology), workspace) {}

    // The same with roots given by is_root (a sub-forest: group_edges with
    // include).
    TreeContraction(std::size_t n, IsRoot is_root, std::span<const TreeEdge<Index>> edges,
                    std::shared_ptr<const numa::Topology> topology, ScanWorkspace<Index>* workspace = nullptr)
        : own_(workspace != nullptr ? nullptr : std::make_unique<ScanWorkspace<Index>>()),
          ws_(workspace != nullptr ? *workspace : *own_),
          edges_(ws_.edges),
          child_(ws_.child),
          is_root_(std::move(is_root)),
          sorted_(edges),
          n_(static_cast<Index>(n)),
          none_(static_cast<Index>(n)),
          topology_(std::move(topology)) {
        if (n > std::numeric_limits<Index>::max()) throw std::invalid_argument("tree contraction: Index must hold n");
        if (edges.size() > n) throw std::invalid_argument("tree contraction: more edges than nodes");
        edges_.resize(edges.size());
        child_.resize(n_);
    }

    // Step 1. Calls init(v) for every node v, in parallel. Returns the number
    // of edges, E. Two passes: one over the nodes (init, child_ = self),
    // then one over the edges, through Blocks::select_positions, that copies
    // edge i, records a's child (or none for a branch) at the last edge of
    // a's group, and keeps that edge's position as a's item in the active
    // set.
    template <class Init>
    std::size_t group_edges(Init&& init) {
        return group_edges(init, [](const TreeEdge<Index>&) { return true; });
    }

    // The same on the edges for which include(edge) is true (called once per
    // edge, in parallel); the others are dropped (their parents keep no
    // children). include must accept all or none of a parent's edges.
    template <class Init, class Include>
    std::size_t group_edges(Init&& init, Include&& include) {
        const auto t0 = std::chrono::steady_clock::now();
        ws_.timings = {};
        const std::size_t n = n_, E = sorted_.size();
        topology_->for_ranges(n, [&](std::size_t b, std::size_t e) {
            for (std::size_t v = b; v < e; ++v) {
                init(static_cast<Index>(v));
                child_[v] = static_cast<Index>(v);
            }
        });
        removed_per_round_.clear();
        total_removed_ = 0;
        if (E == 0) {
            ws_.timings.group = ms_since(t0);
            return 0;
        }
        ws_.active_items.resize(E);
        ws_.removed.resize(E);  // each item is removed at most once
        active_.emplace(std::span<Index>(ws_.active_items.data(), E), Blocks<Index>::default_block_size, topology_);
        const TreeEdge<Index>* sorted = sorted_.data();
        TreeEdge<Index>* edges = edges_.data();
        Index* child = child_.data();
        // Positions are processed by the node of their slot, so the copy's
        // pages land on the same node as the active items that use them.
        active_->blocks().select_positions(
            [&](std::size_t i) { return group_position(i, E, include, sorted, edges, child); });
        ws_.timings.group = ms_since(t0);
        return E;
    }

    // Step 2: rounds until the active set is empty (see the top of this
    // file). walk(i, edges, child) -> bool (the working edges and child_, as
    // PMT_RESTRICT pointers); flag(e, out) -> Select::remove, keep
    // (copy_to_first_array, out = e) or move to this round's removed nodes
    // (copy_to_second_array, out = what finish passes on): leaffix_flag or
    // rootfix_flag.
    template <class Walk, class Flag>
    void run(Walk&& walk, Flag&& flag) {
        if (!active_) return;
        Select& active = *active_;
        while (active.length() > 0) {
            hash_.next();
            auto t0 = std::chrono::steady_clock::now();
            active.blocks().parallel_for_blocks([&](Range<Index> block) { contract(block.first, block.last, walk); });
            ws_.timings.walks += ms_since(t0);
            t0 = std::chrono::steady_clock::now();
            const std::size_t moved = active.iterate(flag, ws_.removed.data() + total_removed_);
            removed_per_round_.push_back(moved);
            total_removed_ += moved;
            ws_.timings.select += ms_since(t0);
            ++ws_.timings.rounds;
        }
    }

    // Step 3: f(first, last) for pieces [first, last) of the removed lists
    // (up to 2^14 entries each), round by round from the last, in parallel
    // within a round (timed). Ranges, so that the caller's loop can take its
    // arrays as PMT_RESTRICT parameters along with the list.
    template <class F>
    void finish(F&& f) {
        const auto t0 = std::chrono::steady_clock::now();
        constexpr std::size_t kPiece = std::size_t{1} << 14;
        const Index* end = ws_.removed.data() + total_removed_;
        for (std::size_t r = removed_per_round_.size(); r-- > 0;) {
            const std::size_t m = removed_per_round_[r];
            const Index* round = end - m;
            end = round;
            topology_->parallel_for((m + kPiece - 1) / kPiece, [&](std::size_t p) {
                f(round + p * kPiece, round + std::min(m, (p + 1) * kPiece));
            });
        }
        ws_.timings.finish += ms_since(t0);
    }

    // f(begin, end) for ranges of the nodes, in parallel, timed as part of
    // finish (rootfix's pass over the leaves).
    template <class F>
    void for_node_ranges(F&& f) {
        const auto t0 = std::chrono::steady_clock::now();
        topology_->for_ranges(n_,
                              [&](std::size_t b, std::size_t e) { f(static_cast<Index>(b), static_cast<Index>(e)); });
        ws_.timings.finish += ms_since(t0);
    }

    // The flag of leaffix: a walked-past (spliced) node s is moved to the
    // removed list as its last edge e, rewritten to (s, the node its walk
    // stopped at), whose final attribute s adds at the end; nodes folded into
    // a leaf, and nodes without children left, are done.
    std::uint8_t leaffix_flag(Index e, Index& out) { return leaffix_flag(e, out, edges_.data(), child_.data()); }

    // The flag of rootfix and the direct filter: a node removed by its head
    // this round (walked past, or a leaf at the end of a walk) is moved to
    // the removed list as the node itself, child_[v] = its head. A node left
    // without children becomes a leaf that waits, active, until its head
    // removes it (its edge marked (v, none)); a root is done.
    std::uint8_t rootfix_flag(Index e, Index& out) { return rootfix_flag(e, out, edges_.data(), child_.data()); }

    bool is_anchor_hash(Index v) const { return hash_.top(HashWord{v}, kHashBits) == 0; }
    bool is_root(Index v) const { return is_root_(v); }
    // Through a walk's child pointer (PMT_RESTRICT in the walk): the walks
    // read and write child_ only through it. A leaf has no children; unary
    // nodes that are not anchors are walked by the anchor above them (the
    // chain below that anchor).
    bool is_leaf(const Index* child, Index v) const { return child[v] == v; }
    bool is_walked(const Index* child, Index v) const {
        const Index c = child[v];
        return c != v && c != none_ && !is_anchor_hash(v);
    }

private:
    std::unique_ptr<ScanWorkspace<Index>> own_;  // when the caller passed no workspace
    ScanWorkspace<Index>& ws_;

public:
    Buffer<TreeEdge<Index>>& edges_;  // working copy of the sorted edges
    // Per node: itself (leaf), its child (unary) or none (branch); a removed
    // node holds what finish needs (its head, or where its walk stopped).
    Buffer<Index>& child_;

private:
    // The flags and group_edges' per-position work on PMT_RESTRICT pointers
    // (common/restrict.hpp), as the walks: their stores to the edges and
    // child_ cannot change the members they read (the hash, none_).
    std::uint8_t leaffix_flag(Index e, Index& out, TreeEdge<Index>* PMT_RESTRICT edges,
                              Index* PMT_RESTRICT child) const {
        TreeEdge<Index>& edge = edges[e];
        const Index s = edge.a;
        const bool branch = e > 0 && edges[e - 1].a == s;
        if (edge.b == s && !branch) {  // no children left (or a root: only its self-loop)
            child[s] = s;
            return Select::remove;
        }
        if (child[s] == s) return Select::remove;  // folded into a leaf by a walk
        out = e;
        if (branch) return Select::copy_to_first_array;
        if (child[s] == none_ || is_anchor_hash(s) || is_root(s)) {
            child[s] = edge.b;  // a unary node now (or still)
            return Select::copy_to_first_array;
        }
        edge.b = child[s];  // spliced: the node its walk stopped at
        return Select::copy_to_second_array;
    }

    std::uint8_t rootfix_flag(Index e, Index& out, TreeEdge<Index>* PMT_RESTRICT edges,
                              Index* PMT_RESTRICT child) const {
        TreeEdge<Index>& edge = edges[e];
        const Index s = edge.a;
        const bool branch = e > 0 && edges[e - 1].a == s;
        if (edge.b == s && !branch) {  // no children left
            const bool root = child[s] == s || is_root(s);  // child[s] == s: only its self-loop was left
            child[s] = s;
            if (root) return Select::remove;
            edge.b = none_;  // a leaf, waiting for its head
            out = e;
            return Select::copy_to_first_array;
        }
        if (edge.b == none_) {
            out = e;
            if (child[s] == s) return Select::copy_to_first_array;  // still waiting
            out = s;  // removed by its head
            return Select::copy_to_second_array;
        }
        out = e;
        if (branch) return Select::copy_to_first_array;
        if (child[s] == none_ || is_anchor_hash(s) || is_root(s)) {
            child[s] = edge.b;  // a unary node now (or still)
            return Select::copy_to_first_array;
        }
        out = s;  // walked past by its head
        return Select::copy_to_second_array;
    }

    // group_edges for position i of the E sorted edges: copies the edge (or
    // marks it excluded), and for the last edge of a group records the
    // parent's child (or none for a branch); true: i is the parent's item.
    template <class Include>
    bool group_position(std::size_t i, std::size_t E, Include& include, const TreeEdge<Index>* PMT_RESTRICT sorted,
                        TreeEdge<Index>* PMT_RESTRICT edges, Index* PMT_RESTRICT child) const {
        const TreeEdge<Index> edge = sorted[i];
        if (!include(edge)) {
            edges[i] = {none_, none_};  // no group: a matches no node
            return false;
        }
        edges[i] = edge;
        if (i + 1 < E && sorted[i + 1].a == edge.a) return false;  // not the last edge of a's group
        const bool single = i == 0 || sorted[i - 1].a != edge.a;
        child[edge.a] = single ? edge.b : none_;
        return true;
    }

    // Step 2a for the active items [first, last) of one block.
    template <class Walk>
    void contract(const Index* first, const Index* last, Walk& walk) {
        contract_block(first, last, walk, edges_.data(), child_.data());
    }

    // contract on restricted pointers (common/restrict.hpp): the stores to
    // the edges and child_, here and in the walks, cannot change the members
    // read in the loops (the hash, none_), nor the caller's attributes,
    // which the walks reach through restricted pointers of their own.
    template <class Walk>
    void contract_block(const Index* first, const Index* last, Walk& walk, TreeEdge<Index>* PMT_RESTRICT edges,
                        Index* PMT_RESTRICT child) {
        const Index none = none_;
        for (const Index* it = first; it != last; ++it) {
            const Index e = *it;
            const Index s = edges[e].a;
            if (edges[e].b == none) continue;  // a leaf waiting for its head (rootfix)
            if (!(e > 0 && edges[e - 1].a == s)) {  // one edge
                if (edges[e].b == s) continue;  // a root's self-loop alone: done (flag)
                if (!is_anchor_hash(s) && !is_root(s)) continue;  // walked by the anchor above
                if (walk(e, edges, child)) edges[e].b = s;  // its child was a leaf and went: no children left
                continue;
            }
            // A branch: walk its edges from the last one down, moving the
            // remaining ones to the end of the group.
            Index kept = 0;
            bool self_loop = false;
            for (Index i = e;; --i) {
                if (edges[i].b == s) {  // a root's self-loop: stays, not walked
                    self_loop = true;
                    edges[e - kept].b = s;
                    ++kept;
                } else if (!walk(i, edges, child)) {
                    edges[e - kept].b = edges[i].b;
                    ++kept;
                }
                if (i == 0 || edges[i - 1].a != s) break;
            }
            if (kept == 0 || (kept == 1 && self_loop)) {
                edges[e].b = s;              // no children left: a group of one edge (s, s)
                if (self_loop) child[s] = s;  // a root: done (nobody walks into a root)
                kept = 1;
            }
            if (kept <= e && edges[e - kept].a == s) edges[e - kept].a = none;  // ends the shortened group
        }
    }

    IsRoot is_root_;
    std::span<const TreeEdge<Index>> sorted_;
    Index n_;     // the nodes 0, ..., n - 1
    Index none_;  // n: no node (a branch in child_, an excluded edge, a waiting leaf's edge)
    std::shared_ptr<const numa::Topology> topology_;
    std::optional<Select> active_;  // the active set, in ws_.active_items
    std::vector<std::size_t> removed_per_round_;
    std::size_t total_removed_ = 0;
    RoundHash<HashWord> hash_;
};

}  // namespace pmt::detail
