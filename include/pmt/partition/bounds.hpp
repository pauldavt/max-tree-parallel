#pragma once

// Step 2 of partition_graph (partition.hpp): the k - 1 bounds between parts,
// as quantile keys (in the context) and as (value key, index) (in the output).

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "pmt/partition/context.hpp"
#include "pmt/partition/graph.hpp"
#include "pmt/partition/quantiles.hpp"

namespace pmt::detail {

// Sets c.bounds, and out.bound_key and out.bound_index.
template <QuantileMethod Method, class T, class Index>
void set_bounds(PartitionContext<T, Index>& c) {
    using ValueKey = typename PartitionedGraph<T, Index>::ValueKey;
    auto& out = c.out;
    const std::size_t N = c.image.size();
    const int index_bits = std::max(1, static_cast<int>(std::bit_width(N - 1)));
    c.bounds = choose_bounds<Method>(c.values, index_bits, out.tiles, c.k, out.sample_factor, c.topology,
                                     c.tile_split);
    out.bound_key.resize(c.k - 1);
    out.bound_index.resize(c.k - 1);
    for (unsigned i = 0; i + 1 < c.k; ++i) {
        const QuantileKey b = c.bounds[i];
        if (b == kKeyAboveAll) {  // above every key (indices are below Index's maximum)
            out.bound_key[i] = std::numeric_limits<ValueKey>::max();
            out.bound_index[i] = std::numeric_limits<Index>::max();
        } else {
            out.bound_key[i] = static_cast<ValueKey>(b.value);
            out.bound_index[i] = static_cast<Index>(b.index);
        }
    }
}

}  // namespace pmt::detail
