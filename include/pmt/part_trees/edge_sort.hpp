#pragma once

// Sorting a part's edges on the key of their lower endpoint's value.

#include <bit>
#include <cstddef>
#include <vector>

#include "pmt/common/radix_sort.hpp"

namespace pmt {

namespace detail {

// An item of the sort: an edge with its digit.
template <class Edge, class Digit>
struct EdgeSortItem {
    Digit digit;
    Edge edge;
};

// Stable sort of edges[0..n) on digits[i] <= max_digit, into out, with
// radix_sort (common/radix_sort.hpp) on (digit, edge) items: one counting
// pass if max_digit < 2^16, else digits of at most 11 bits (2048 buckets:
// the counters and write positions stay in cache). The last pass writes the
// edges. a and b: n items of scratch each (a is used from 2 passes on, b from
// 3; with max_digit < 2^16 neither, and they may be null), given by the caller so that they can be placed on the NUMA node of
// the part (part_maxtrees).
template <class Edge, class Digit>
void sort_edges(const Edge* edges, const Digit* digits, std::size_t n, Digit max_digit, Edge* out,
                EdgeSortItem<Edge, Digit>* a, EdgeSortItem<Edge, Digit>* b, std::vector<std::size_t>& count) {
    using Item = EdgeSortItem<Edge, Digit>;
    const int bits = static_cast<int>(std::bit_width(max_digit));
    const int max_digit_bits = bits <= 16 ? 16 : 11;
    radix_sort(
        n, [edges, digits](std::size_t i) { return Item{digits[i], edges[i]}; },
        [](const Item& x) { return x.digit; }, bits, max_digit_bits,
        [out](std::size_t pos, const Item& x) { out[pos] = x.edge; }, a, b, count);
}

}  // namespace detail

}  // namespace pmt
