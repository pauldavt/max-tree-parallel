#pragma once

// Step 4 of partition_graph (partition.hpp): the graph of each part, in node
// numbers within the part.

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "pmt/common/buffer.hpp"
#include "pmt/partition/context.hpp"

namespace pmt::detail {

// 4. Gather the graph of each part: number its nodes (per part, tile by
//    tile), then write its edges in those numbers. The rounds' scratch
//    `root` now maps pixels to node numbers.
template <class T, class Index>
void gather_parts(const PartitionContext<T, Index>& c) {
    auto& out = c.out;
    const unsigned k = c.k;
    const auto values = c.values;
    Index* parent = c.out.parent.data();
    Index* root = c.out.root.data();
    using Edge = BasicEdge<Index>;
    Index* number = root;
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    const auto lap = [&t0](double& ms) {
        const auto t = Clock::now();
        ms = std::chrono::duration<double, std::milli>(t - t0).count();
        t0 = t;
    };
    c.for_tiles(
        [&](std::size_t t) {
            auto& g = out.tiles[t];
            // Edges within a part, and the cross edges, all within a part now.
            // (Node counts: assign_parts.) Four interleaved counters per part:
            // consecutive edges are often in the same part, and one counter
            // would make each increment wait for the previous one.
            thread_local std::vector<std::size_t> count4;
            count4.assign(4 * k, 0);
            std::size_t* c4 = count4.data();
            const std::uint32_t* ep = g.edge_parts.data();
            for (std::size_t i = 0; i < g.edges.size(); ++i) {
                const std::uint32_t lo = ep[i] & 0xFFFF;
                c4[4 * lo + (i & 3)] += (ep[i] >> 16) == lo;
            }
            for (std::size_t j = 0; j < g.cross.size(); ++j)
                c4[4 * (g.cross_parts[j] & 0xFFFF) + (j & 3)] += g.cross[j].a != g.cross[j].b;
            g.part_count.resize(k);
            for (unsigned p = 0; p < k; ++p) g.part_count[p] = c4[4 * p] + c4[4 * p + 1] + c4[4 * p + 2] + c4[4 * p + 3];
        });
    lap(out.timings.gather_count);
    out.offsets.assign(k + 1, 0);
    out.node_offsets.assign(k + 1, 0);
    std::vector<std::size_t> tile_offset(out.tiles.size() * k), tile_node_offset(out.tiles.size() * k);
    for (unsigned p = 0; p < k; ++p) {
        std::size_t sum = out.offsets[p], nodes_sum = 0;
        for (std::size_t t = 0; t < out.tiles.size(); ++t) {
            tile_offset[t * k + p] = sum;
            sum += out.tiles[t].part_count[p];
            tile_node_offset[t * k + p] = nodes_sum;  // within the part
            nodes_sum += out.tiles[t].node_count[p];
        }
        out.offsets[p + 1] = sum;
        out.node_offsets[p + 1] = out.node_offsets[p] + nodes_sum;
    }
    out.edges.resize(out.offsets[k]);
    out.edge_values.resize(out.offsets[k]);
    out.nodes.resize(out.node_offsets[k]);
    out.node_parent.resize(out.node_offsets[k]);
    lap(out.timings.gather_offsets);
    c.for_tiles(
        [&](std::size_t t) {
            auto& g = out.tiles[t];
            // The tile's nodes are in key order, so each part's nodes are one
            // run of them (assign_parts), numbered consecutively.
            g.node_number.resize(g.nodes.size());
            for (std::size_t p = 0, i0 = 0; p < k; ++p) {
                const std::size_t len = g.node_count[p];
                const std::size_t first = tile_node_offset[t * k + p];  // number of node i0
                Index* nodes = out.nodes.data() + out.node_offsets[p] + first;
                Index* node_parent = out.node_parent.data() + out.node_offsets[p] + first;
                for (std::size_t j = 0; j < len; ++j) {
                    const auto l = static_cast<Index>(first + j);
                    g.node_number[i0 + j] = l;
                    nodes[j] = g.nodes[i0 + j];
                    node_parent[j] = l;
                }
                i0 += len;
            }
            // number[] only where it is read: endpoints of global edges (face
            // nodes) and of cross edges (endpoints of the initial ones, among
            // them every component's parent), and component roots.
            for (const std::uint16_t i : g.face_positions) number[g.nodes[i]] = g.node_number[i];
            // The bound in a local: the stores to number could change g.n_local (64-bit Index).
            const std::size_t n_local = g.n_local;
            for (std::size_t j = 0; j < n_local; ++j)
                if (g.edge_parts[j] >> 16 != (g.edge_parts[j] & 0xFFFF)) {
                    const std::uint32_t pos_a = g.local_positions[j] & 0xFFFF, pos_b = g.local_positions[j] >> 16;
                    number[g.nodes[pos_a]] = g.node_number[pos_a];
                    number[g.nodes[pos_b]] = g.node_number[pos_b];
                }
            // Only component roots got parents in the rounds (their numbers:
            // the roots in key order, as in comp_roots).
            for (std::size_t i = 0, r = 0; i < g.nodes.size() && r < g.comp_roots.size(); ++i)
                if (g.nodes[i] == g.comp_roots[r]) {
                    if (parent[g.nodes[i]] != g.nodes[i])
                        out.node_parent[out.node_offsets[g.node_parts[i]] + g.node_number[i]] =
                            PartitionedGraph<T, Index>::kFixed;
                    ++r;
                }
        });
    lap(out.timings.gather_number);
    c.for_tiles(
        [&](std::size_t t) {
            thread_local std::vector<std::size_t> pos_copy;  // see next_copy
            pos_copy.assign(&tile_offset[t * k], &tile_offset[t * k] + k);
            std::size_t* pos = pos_copy.data();
            const auto& g = out.tiles[t];
            Edge* edges = out.edges.data();
            T* edge_values = out.edge_values.data();
            // Loop bounds in locals: the pos[...]++ stores (size_t) could
            // change g.n_local, which would be reloaded every iteration.
            const std::size_t n_local = g.n_local, n_edges = g.edges.size(), n_cross = g.cross.size();
            for (std::size_t j = 0; j < n_local; ++j)
                if (g.edge_parts[j] >> 16 == (g.edge_parts[j] & 0xFFFF)) {
                    const std::uint32_t pos_a = g.local_positions[j] & 0xFFFF, pos_b = g.local_positions[j] >> 16;
                    const std::size_t o = pos[g.edge_parts[j] & 0xFFFF]++;
                    edges[o] = {g.node_number[pos_a], g.node_number[pos_b]};
                    edge_values[o] = g.node_values[pos_a];
                }
            const T* gv = g.global_values.data() - 2 * n_local;
            for (std::size_t j = n_local; j < n_edges; ++j)
                if (g.edge_parts[j] >> 16 == (g.edge_parts[j] & 0xFFFF)) {
                    const std::size_t o = pos[g.edge_parts[j] & 0xFFFF]++;
                    edges[o] = {number[g.edges[j].a], number[g.edges[j].b]};
                    edge_values[o] = gv[2 * j];
                }
            for (std::size_t j = 0; j < n_cross; ++j)
                if (g.cross[j].a != g.cross[j].b) {
                    const std::size_t o = pos[g.cross_parts[j] & 0xFFFF]++;
                    edges[o] = {number[g.cross[j].a], number[g.cross[j].b]};
                    edge_values[o] = values[g.cross[j].a];
                }
        });
    lap(out.timings.gather_write);
}

}  // namespace pmt::detail
