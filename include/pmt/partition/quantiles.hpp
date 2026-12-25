#pragma once

// Step 2 of partition_graph: the k - 1 bounds between parts.

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>


#include "pmt/common/parallel_radix_sort.hpp"
#include "pmt/common/random.hpp"
#include "pmt/common/image.hpp"
#include "pmt/common/sort_key.hpp"
#include "pmt/partition/graph.hpp"
#include "pmt/parallel/numa.hpp"

namespace pmt {

namespace detail {

// Quantile key of a node of value v and index x: (sort_key(v), x), compared
// in that order, so every node has its own key, whatever the values. The
// radix select reads it as one number of value_bits + index_bits bits, the
// value above the index (QuantileBits).
struct QuantileKey {
    std::uint64_t value = 0, index = 0;
    friend auto operator<=>(const QuantileKey&, const QuantileKey&) = default;
};

template <class T, class Index>
QuantileKey quantile_key(T v, Index x) {
    return {static_cast<std::uint64_t>(sort_key(v)), static_cast<std::uint64_t>(x)};
}

// A key above every node's: values fit in value_bits, indices are below the
// index type's maximum.
inline constexpr QuantileKey kKeyAboveAll{~std::uint64_t{0}, ~std::uint64_t{0}};

inline constexpr std::uint64_t low_mask(int bits) {
    return bits >= 64 ? ~std::uint64_t{0} : (std::uint64_t{1} << bits) - 1;
}

// Bit layout of the keys as one number: the value's value_bits bits above
// the index's index_bits bits (at most 64 each).
struct QuantileBits {
    int value_bits = 0, index_bits = 0;

    [[nodiscard]] int total() const { return value_bits + index_bits; }

    // The key with its low `bits` bits cleared.
    [[nodiscard]] QuantileKey prefix(QuantileKey k, int bits) const {
        if (bits <= index_bits) {
            k.index &= ~low_mask(bits);
        } else {
            k.index = 0;
            k.value &= ~low_mask(bits - index_bits);
        }
        return k;
    }
    // Bits [shift, shift + d) of the key, d <= 16, shift + d <= total().
    [[nodiscard]] std::uint64_t digit(QuantileKey k, int shift, int d) const {
        const std::uint64_t m = low_mask(d);
        if (shift >= index_bits) return (k.value >> (shift - index_bits)) & m;
        if (shift + d <= index_bits) return (k.index >> shift) & m;
        return ((k.index >> shift) | (k.value << (index_bits - shift))) & m;
    }
    // Prefix k (bits [shift, ...) clear) with digit j at bits [shift, ...).
    [[nodiscard]] QuantileKey with_digit(QuantileKey k, int shift, std::uint64_t j) const {
        if (shift >= index_bits) {
            k.value |= j << (shift - index_bits);
        } else {
            k.index |= (j << shift) & low_mask(index_bits);
            if (index_bits - shift < 64) k.value |= j >> (index_bits - shift);
        }
        return k;
    }
    // k + 2^s (s < total()), or kKeyAboveAll past the largest key.
    [[nodiscard]] QuantileKey advance(QuantileKey k, int s) const {
        std::uint64_t carry = 1;
        if (s < index_bits) {
            const std::uint64_t sum = k.index + (std::uint64_t{1} << s);
            const bool wrapped = index_bits == 64 ? sum < k.index : sum > low_mask(index_bits);
            k.index = sum & low_mask(index_bits);
            if (!wrapped) return k;
        } else {
            carry = std::uint64_t{1} << (s - index_bits);
        }
        const std::uint64_t sum = k.value + carry;
        if (sum < k.value || sum > low_mask(value_bits)) return kKeyAboveAll;
        k.value = sum;
        return k;
    }
};

// Bounds by sorting a random sample of lower-endpoint keys (every edge if
// n_samples >= the number of edges). Sample i is edge random.below(i, edges)
// (counter-based, so the bounds do not depend on the thread count),
// and sorted by parallel_radix_sort on all kb.total() bits of the key.
template <class Values, class TileGraph>
std::vector<QuantileKey> sample_bounds(Values values, QuantileBits kb, const std::vector<TileGraph>& tg,
                                       unsigned k, std::size_t n_samples, const numa::Topology& topology) {
    std::vector<std::size_t> edge_start(tg.size() + 1, 0);
    for (std::size_t t = 0; t < tg.size(); ++t) edge_start[t + 1] = edge_start[t] + tg[t].edges.size();
    const std::size_t n_edges = edge_start.back();
    const bool all = n_samples >= n_edges;
    n_samples = std::min(n_samples, n_edges);
    std::vector<QuantileKey> sample(n_samples);
    constexpr std::size_t kChunk = 4096;
    const Random random(12345);
    topology.parallel_for((n_samples + kChunk - 1) / kChunk, [&](std::size_t chunk) {
        const std::size_t end = std::min(n_samples, (chunk + 1) * kChunk);
        for (std::size_t i = chunk * kChunk; i < end; ++i) {
            const std::size_t e = all ? i : static_cast<std::size_t>(random.below(i, n_edges));
            const std::size_t t = static_cast<std::size_t>(
                std::upper_bound(edge_start.begin(), edge_start.end(), e) - edge_start.begin() - 1);
            const auto a = tg[t].edges[e - edge_start[t]].a;
            sample[i] = quantile_key(values[a], a);
        }
    });
    std::vector<QuantileKey> tmp(n_samples);
    parallel_radix_sort(std::span<QuantileKey>(sample), std::span<QuantileKey>(tmp),
                        [kb](const QuantileKey& x, int shift, int bits) {
                            return static_cast<std::size_t>(kb.digit(x, shift, bits));
                        },
                        kb.total(), topology);
    std::vector<QuantileKey> bounds(k - 1);
    for (unsigned i = 1; i < k; ++i) bounds[i - 1] = sample[i * n_samples / k];
    return bounds;
}

// Bounds by MSD radix select over the keys of all lower endpoints: target i
// is the key of rank i E / k. Each level counts, in parallel, the next digit
// of the keys that fall in an interval still holding a target; a target is
// done when a digit boundary lies within `tol` ranks of it (the first digit
// is the value, so such a bound falls between values) or the interval holds
// one key. Keys are distinct per node, so equal values are split by index.
// Count: the type of the histogram counts, for at least the number of edges.
template <class T, class Count, class TileGraph>
std::vector<QuantileKey> histogram_bounds(QuantileBits kb, const std::vector<TileGraph>& tg, unsigned k,
                                          const numa::Topology& topology, std::span<const std::size_t> tile_split) {
    std::uint64_t n_edges = 0;
    for (const auto& g : tg) n_edges += g.edges.size();
    const std::uint64_t tol = n_edges / k / 50;  // 2% of a part

    struct Target {
        std::uint64_t rank;
        QuantileKey lo{};  // the interval: keys with this prefix (above `bits`)
        std::uint64_t base = 0;  // ranks below the interval
        QuantileKey bound{};
        bool done = false;
    };
    std::vector<Target> targets(k - 1);
    for (unsigned i = 1; i < k; ++i) targets[i - 1].rank = n_edges * i / k;
    int bits = kb.total();  // width of every active interval

    // Chunks of contiguous tiles, one per thread of each node, within the
    // node's tiles: chunk c holds tiles [chunk_begin[c], chunk_begin[c + 1]).
    std::vector<std::size_t> chunk_begin, chunk_split(topology.size() + 1);
    for (std::size_t i = 0; i < topology.size(); ++i) {
        chunk_split[i] = chunk_begin.size();
        const std::size_t tiles = tile_split[i + 1] - tile_split[i];
        const std::size_t c = std::min<std::size_t>(static_cast<std::size_t>(topology.concurrency(i)), tiles);
        for (std::size_t j = 0; j < c; ++j) chunk_begin.push_back(tile_split[i] + tiles * j / c);
    }
    chunk_split[topology.size()] = chunk_begin.size();
    const std::size_t chunks = chunk_begin.size();
    chunk_begin.push_back(tg.size());
    std::vector<std::vector<Count>> hist(chunks);
    std::vector<QuantileKey> active;
    std::vector<std::uint64_t> counts_below;
    for (int level = 0;; ++level) {
        active.clear();
        for (const auto& t : targets)
            if (!t.done && (active.empty() || active.back() != t.lo)) active.push_back(t.lo);
        if (active.empty()) break;
        // Digit width: the value first, later so that a level's histograms
        // stay near 2^20 counts.
        int d = level == 0 ? std::min(kb.value_bits, 16)
                           : std::max(4, 20 - static_cast<int>(std::bit_width(active.size() - 1)));
        d = std::min({d, 16, bits});
        const int shift = bits - d;
        const std::size_t buckets = std::size_t{1} << d;
        topology.parallel_for(
            std::span<const std::size_t>(chunk_split),
            [&](std::size_t c) {
                auto& h = hist[c];
                h.assign(active.size() * buckets, 0);
                for (std::size_t t = chunk_begin[c]; t < chunk_begin[c + 1]; ++t)
                    for (std::size_t j = 0; j < tg[t].edges.size(); ++j) {
                        const auto e = tg[t].edges[j];
                        // value(a): of a node of the tile, or stored with the global edge
                        const T va = j < tg[t].n_local ? tg[t].node_values[tg[t].local_positions[j] & 0xFFFF]
                                                       : tg[t].global_values[2 * (j - tg[t].n_local)];
                        const QuantileKey ka = quantile_key(va, e.a);
                        const QuantileKey lo = kb.prefix(ka, bits);
                        const auto it = std::lower_bound(active.begin(), active.end(), lo);
                        if (it == active.end() || *it != lo) continue;
                        ++h[static_cast<std::size_t>(it - active.begin()) * buckets + kb.digit(ka, shift, d)];
                    }
            });
        // counts_below[a * (buckets + 1) + j]: keys of interval a below digit j.
        counts_below.assign(active.size() * (buckets + 1), 0);
        topology.parallel_for(
            active.size(),
            [&](std::size_t a) {
                std::uint64_t sum = 0;
                for (std::size_t j = 0; j < buckets; ++j) {
                    counts_below[a * (buckets + 1) + j] = sum;
                    for (const auto& h : hist) sum += h[a * buckets + j];
                }
                counts_below[a * (buckets + 1) + buckets] = sum;
            });
        for (auto& t : targets) {
            if (t.done) continue;
            const std::size_t a = static_cast<std::size_t>(std::lower_bound(active.begin(), active.end(), t.lo) - active.begin());
            const std::uint64_t* c = &counts_below[a * (buckets + 1)];
            const std::uint64_t r = t.rank - t.base;
            // Digit j with c[j] <= r < c[j + 1].
            const std::size_t j = static_cast<std::size_t>(std::upper_bound(c, c + buckets + 1, r) - c) - 1;
            const QuantileKey sub = kb.with_digit(t.lo, shift, j);
            if (r - c[j] <= tol || shift == 0) {
                t.bound = sub;
                t.done = true;
            } else if (c[j + 1] - r <= tol) {
                t.bound = kb.advance(sub, shift);
                t.done = true;
            } else {
                t.lo = sub;
                t.base += c[j];
            }
        }
        bits = shift;
    }
    std::vector<QuantileKey> bounds(k - 1);
    for (unsigned i = 0; i + 1 < k; ++i) bounds[i] = targets[i].bound;
    std::sort(bounds.begin(), bounds.end());
    return bounds;
}

// Number of samples of QuantileMethod::Sample: c k log2(k), at least k.
inline std::size_t sample_count(unsigned k, double c) {
    const double n = c * k * std::log2(static_cast<double>(k));
    return std::max<std::size_t>(k, static_cast<std::size_t>(std::ceil(n)));
}

// k - 1 sorted bounds; kKeyAboveAll lies above every key. index_bits: the
// width of the image's pixel indices; sample_factor: c of the Sample method.
template <QuantileMethod Method, class T, class TileGraph>
std::vector<QuantileKey> choose_bounds(PixelView<T> values, int index_bits, const std::vector<TileGraph>& tg,
                                       unsigned k, double sample_factor, const numa::Topology& topology,
                                       std::span<const std::size_t> tile_split) {
    std::size_t n_edges = 0;
    for (const auto& g : tg) n_edges += g.edges.size();
    if (k == 1) return {};
    if (n_edges == 0) return std::vector<QuantileKey>(k - 1, kKeyAboveAll);
    const QuantileBits kb{std::numeric_limits<decltype(sort_key(T{}))>::digits, index_bits};
    if constexpr (Method == QuantileMethod::Sample) {
        return sample_bounds(values, kb, tg, k, sample_count(k, sample_factor), topology);
    } else {
        (void)sample_factor;
        if (n_edges <= std::numeric_limits<std::uint32_t>::max())
            return histogram_bounds<T, std::uint32_t>(kb, tg, k, topology, tile_split);
        return histogram_bounds<T, std::uint64_t>(kb, tg, k, topology, tile_split);
    }
}

}  // namespace detail

}  // namespace pmt
