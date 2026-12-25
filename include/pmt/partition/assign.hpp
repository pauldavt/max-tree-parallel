#pragma once

// Start of step 3 of partition_graph (partition.hpp): the part of every graph
// node, the components within parts, and the edges between parts.

#include <cstddef>
#include <cstdint>
#include <vector>

#include "pmt/partition/context.hpp"
#include "pmt/partition/union_find.hpp"

namespace pmt::detail {

// Parts of the nodes, and components within parts. A tile's nodes are in
// key order, so their parts follow from one walk along the bounds; local
// edges within a part propagate components down the tile tree, in
// positions within the tile's nodes; edges between parts go to `cross`.
template <class T, class Index>
void assign_parts(const PartitionContext<T, Index>& c) {
    auto& out = c.out;
    const unsigned k = c.k;
    const auto less = c.less;
    const std::vector<QuantileKey>& bounds = c.bounds;
    Index* comp = c.out.comp.data();
    using Edge = BasicEdge<Index>;
    c.for_tiles(
        [&](std::size_t t) {
            auto& g = out.tiles[t];
            const std::size_t n_nodes = g.nodes.size();
            g.node_parts.resize(n_nodes);
            // Nodes are in key order, so their parts do not decrease: count
            // the nodes per part at the changes of part.
            g.node_count.assign(k, 0);
            std::uint32_t p = 0;
            std::size_t start = 0;
            for (std::size_t i = 0; i < n_nodes; ++i) {
                const QuantileKey kx = quantile_key(g.node_values[i], g.nodes[i]);
                while (p + 1 < k && kx >= bounds[p]) {
                    g.node_count[p++] = i - start;
                    start = i;
                }
                g.node_parts[i] = static_cast<std::uint16_t>(p);
            }
            g.node_count[p] = n_nodes - start;
            thread_local std::vector<std::uint16_t> local_comp;  // position of the component's root
            local_comp.resize(n_nodes);
            for (std::size_t i = 0; i < n_nodes; ++i) local_comp[i] = static_cast<std::uint16_t>(i);
            g.edge_parts.resize(g.edges.size());
            g.cross.clear();
            g.cross_parts.clear();
            for (std::size_t j = 0; j < g.n_local; ++j) {
                const std::uint32_t pos_a = g.local_positions[j] & 0xFFFF, pos_b = g.local_positions[j] >> 16;
                const std::uint32_t pa = g.node_parts[pos_a], pb = g.node_parts[pos_b];
                g.edge_parts[j] = pa | pb << 16;
                if (pa == pb) {
                    local_comp[pos_b] = local_comp[pos_a];
                } else {
                    g.cross.push_back(g.edges[j]);
                    g.cross_parts.push_back(pa | pb << 16);
                }
            }
            // comp[] only where finds start: endpoints of edges between tiles
            // (face nodes) or parts, and the roots.
            g.comp_roots.clear();
            g.comp_root_parts.clear();
            for (std::size_t i = 0; i < n_nodes; ++i)
                if (local_comp[i] == i) {
                    comp[g.nodes[i]] = g.nodes[i];
                    g.comp_roots.push_back(g.nodes[i]);
                    g.comp_root_parts.push_back(g.node_parts[i]);
                }
            for (const std::uint16_t i : g.face_positions) comp[g.nodes[i]] = g.nodes[local_comp[i]];
            for (std::size_t j = 0; j < g.n_local; ++j)
                if (g.edge_parts[j] >> 16 != (g.edge_parts[j] & 0xFFFF)) {
                    const std::uint32_t pos_a = g.local_positions[j] & 0xFFFF, pos_b = g.local_positions[j] >> 16;
                    comp[g.nodes[pos_a]] = g.nodes[local_comp[pos_a]];
                    comp[g.nodes[pos_b]] = g.nodes[local_comp[pos_b]];
                }
            const T* gv = g.global_values.data() - 2 * g.n_local;
            for (std::size_t j = g.n_local; j < g.edges.size(); ++j) {
                const Edge e = g.edges[j];
                const std::uint32_t pa = c.part_of_key(gv[2 * j], e.a), pb = c.part_of_key(gv[2 * j + 1], e.b);
                g.edge_parts[j] = pa | pb << 16;
                if (pa != pb) {
                    g.cross.push_back(e);
                    g.cross_parts.push_back(pa | pb << 16);
                }
            }
        });
    // Global edges within a part join components across tiles.
    c.for_tiles(
        [&](std::size_t t) {
            const auto& g = out.tiles[t];
            for (std::size_t i = g.n_local; i < g.edges.size(); ++i)
                if (g.edge_parts[i] >> 16 == (g.edge_parts[i] & 0xFFFF))
                    unite(comp, less, g.edges[i].a, g.edges[i].b);
        });
}

}  // namespace pmt::detail
