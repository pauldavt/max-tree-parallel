#pragma once

// State shared by the steps of partition_graph (partition.hpp).

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "pmt/common/image.hpp"
#include "pmt/partition/graph.hpp"
#include "pmt/partition/quantiles.hpp"
#include "pmt/partition/union_find.hpp"
#include "pmt/parallel/numa.hpp"
#include "pmt/tile/tile_maxtrees.hpp"

namespace pmt::detail {

// State shared by the steps of partition_graph: the inputs, the split of the
// tiles over the NUMA nodes, and the bounds between parts (set by step 2).
template <class T, class Index>
struct PartitionContext {
    PixelView<T> image;  // T: pixel_code_t of the image's type
    unsigned k;
    PartitionedGraph<T, Index>& out;
    const numa::Topology& topology;
    PixelView<T> values;
    KeyLess<PixelView<T>> less;
    std::vector<std::size_t> tile_split;  // tiles of each node (Topology::split)
    std::vector<QuantileKey> bounds;      // step 2: k - 1 sorted bounds

    // f(t) for every tile t, on the tile's node.
    template <class F>
    void for_tiles(F&& f) const {
        topology.parallel_for(std::span<const std::size_t>(tile_split), f);
    }

    // Part of a node of value v and index x: the number of bounds <= its key.
    std::uint32_t part_of_key(T v, Index x) const {
        const QuantileKey kx = quantile_key(v, x);
        if (k <= 16) {  // count the bounds <= key, without branches
            std::uint32_t p = 0;
            for (unsigned i = 0; i + 1 < k; ++i) p += bounds[i] <= kx;
            return p;
        }
        return static_cast<std::uint32_t>(std::upper_bound(bounds.begin(), bounds.end(), kx) - bounds.begin());
    }
    std::uint32_t part_of(Index x) const { return part_of_key(values[x], x); }
};

}  // namespace pmt::detail
