#pragma once

// Step 3 of partition_graph (partition.hpp): bisection rounds, until every
// edge lies within one part.

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "pmt/partition/context.hpp"
#include "pmt/partition/union_find.hpp"

namespace pmt::detail {

// Ranges of parts in bisection round `round`: part p is in the upper half of
// its range if up[p]. Ranges [lo, hi) split at lo + (hi - lo) / 2.
inline std::vector<std::vector<std::uint8_t>> bisection_rounds(unsigned k) {
    std::vector<std::vector<std::uint8_t>> rounds;
    std::vector<std::pair<unsigned, unsigned>> ranges{{0, k}};
    for (;;) {
        std::vector<std::uint8_t> up(k, 0);
        std::vector<std::pair<unsigned, unsigned>> next;
        bool split = false;
        for (auto [lo, hi] : ranges) {
            if (hi - lo < 2) {
                next.emplace_back(lo, hi);
                continue;
            }
            split = true;
            const unsigned mid = lo + (hi - lo) / 2;
            for (unsigned p = mid; p < hi; ++p) up[p] = 1;
            next.emplace_back(lo, mid);
            next.emplace_back(mid, hi);
        }
        if (!split) return rounds;
        rounds.push_back(std::move(up));
        ranges = std::move(next);
    }
}

// 3. Bisection rounds. Components of the upper half are components within
// parts (roots never reappear, so the lists of assign_parts stay a
// superset) joined by cross edges.
template <class T, class Index>
void bisect(const PartitionContext<T, Index>& c) {
    auto& out = c.out;
    const unsigned k = c.k;
    const auto less = c.less;
    Index* parent = c.out.parent.data();
    Index* root = c.out.root.data();
    Index* comp = c.out.comp.data();
    using Edge = BasicEdge<Index>;
    auto upper_root = [&](Index x) { return find(root, find(comp, x)); };
    for (const auto& up_table : bisection_rounds(k)) {
        const std::uint8_t* up = up_table.data();  // indexed by part
        // a) Upper-half components start as singletons.
        c.for_tiles(
            [&](std::size_t t) {
                const auto& g = out.tiles[t];
                for (std::size_t i = 0; i < g.comp_roots.size(); ++i)
                    if (up[g.comp_root_parts[i]]) root[g.comp_roots[i]] = g.comp_roots[i];
            });
        // b) Cross edges within the upper half join them; edges from the
        //    lower to the upper half are collected.
        c.for_tiles(
            [&](std::size_t t) {
                auto& g = out.tiles[t];
                g.crossing.clear();
                for (std::size_t j = 0; j < g.cross.size(); ++j) {
                    const Edge e = g.cross[j];
                    if (e.a == e.b) continue;
                    const bool ua = up[g.cross_parts[j] & 0xFFFF], ub = up[g.cross_parts[j] >> 16];
                    if (ua) unite(root, less, find(comp, e.a), find(comp, e.b));
                    else if (ub) g.crossing.push_back(static_cast<std::uint32_t>(j));
                }
            });
        // c) The parent of a component (of its root, the lowest node) is the
        //    highest lower-half node adjacent to it.
        c.for_tiles(
            [&](std::size_t t) {
                const auto& g = out.tiles[t];
                for (const std::uint32_t j : g.crossing) {
                    const Edge e = g.cross[j];
                    const Index r = upper_root(e.b);
                    Index cur = load(parent[r]);
                    while ((cur == r || less(cur, e.a)) &&
                           !std::atomic_ref(parent[r]).compare_exchange_weak(cur, e.a, std::memory_order_relaxed)) {
                    }
                }
            });
        // d) Replace edge (a, b) by (a, parent of b's component), now within
        //    the lower half, unless a is that parent. An edge that now lies
        //    within a part stays a cross edge: step b joins its components
        //    in later rounds.
        c.for_tiles(
            [&](std::size_t t) {
                auto& g = out.tiles[t];
                for (const std::uint32_t j : g.crossing) {
                    const Edge e = g.cross[j];
                    const Index p = parent[upper_root(e.b)];
                    if (p == e.a) {
                        g.cross[j] = {e.a, e.a};
                        continue;
                    }
                    g.cross[j] = {e.a, p};
                    g.cross_parts[j] = (g.cross_parts[j] & 0xFFFF) | c.part_of(p) << 16;
                }
            });
    }
}

}  // namespace pmt::detail
