#pragma once

// Sorting the pixels of a tile (or image) by value.

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

#include "pmt/common/radix_sort.hpp"
#include "pmt/common/sort_key.hpp"

namespace pmt {

namespace detail {

template <class T, class Index>
struct SortItem {
    decltype(sort_key(T{})) key;
    Index index;
};

// Stable LSD radix sort of the pixels on sort_key(f), 11 bits per pass
// (radix_sort, common/radix_sort.hpp), on (key, pixel) items. Writes `order`
// and, unless null, each pixel's rank (its position in `order`). a and b:
// scratch, resized to n.
template <class T, class Index>
void radix_sort_keys(std::span<const T> f, std::span<Index> order, Index* rank,
                     std::vector<SortItem<T, Index>>& a, std::vector<SortItem<T, Index>>& b) {
    using Key = decltype(sort_key(T{}));
    using Item = SortItem<T, Index>;
    const std::size_t n = f.size();
    if (n == 0) return;
    if (a.size() < n) a.resize(n);
    if (b.size() < n) b.resize(n);
    // Digits of 11 bits (3 passes for 32-bit keys, 6 for 64-bit): on tiles,
    // 0.8-1.0 of the time of 8-bit digits (4 and 8 passes); 16-bit digits
    // were slower for 32-bit keys. Counters of 32 bits for indices narrower
    // than 32 bits (they hold n), so the histograms (3 x 2048) stay in L1.
    constexpr int kDigit = 11;
    using Count = std::conditional_t<(sizeof(Index) < 4), std::uint32_t, std::size_t>;
    thread_local std::vector<Count> count;
    const T* v = f.data();
    Index* out = order.data();
    // sort_key costs a few operations except for unsigned integers: compute
    // it once, in the counting pass (StoreItems).
    constexpr bool kStore = !(std::is_integral_v<T> && std::is_unsigned_v<T>);
    radix_sort_fixed<8 * static_cast<int>(sizeof(Key)), kDigit, kStore>(
        n, [v](std::size_t i) { return Item{sort_key(v[i]), static_cast<Index>(i)}; },
        [](const Item& x) { return x.key; },
        [out, rank](std::size_t pos, const Item& x) {
            out[pos] = x.index;
            if (rank) rank[x.index] = static_cast<Index>(pos);
        },
        a.data(), b.data(), count);
}

// Sorts 0..n-1 by increasing f, stable. `tmp` must have size n.
template <class T, class Index>
void sort_by_value(std::span<const T> f, std::span<Index> order, std::span<Index> tmp) {
    const std::size_t n = f.size();
    if constexpr (std::is_integral_v<T> && std::is_unsigned_v<T> && sizeof(T) <= 2) {
        // LSD radix sort of the indices, 8 bits per pass, keys read from f.
        thread_local std::vector<std::size_t> count;
        const T* v = f.data();
        Index* out = order.data();
        radix_sort_fixed<8 * static_cast<int>(sizeof(T)), 8>(
            n, [](std::size_t i) { return static_cast<Index>(i); }, [v](Index p) { return v[p]; },
            [out](std::size_t pos, Index p) { out[pos] = p; }, tmp.data(),
            static_cast<Index*>(nullptr), count);
    } else {
        (void)tmp;
        std::vector<SortItem<T, Index>> a, b;
        radix_sort_keys<T, Index>(f, order, nullptr, a, b);
    }
}

// Sorts the pixels by increasing value (stable) into `order` and writes each
// pixel's rank (its position in `order`) to `rank`. For 8- and 16-bit values in
// tiles of up to 2^16 pixels: radix_sort on (value << 16 | pixel) keys, so
// that the second pass reads its input sequentially (8-bit values: one pass
// on the pixels); the last scatter writes the ranks as it goes. `keys` is a buffer of at least n elements. Returns
// false (doing nothing) otherwise.
template <class T, class Index>
bool sort_and_rank_small(std::span<const T> f, std::span<Index> order, std::span<Index> rank,
                         std::span<std::uint32_t> keys) {
    const std::size_t n = f.size();
    if constexpr (std::is_integral_v<T> && std::is_unsigned_v<T> && sizeof(T) <= 2) {
        if (n > (std::size_t{1} << 16)) return false;
        thread_local std::vector<std::uint32_t> count;
        const T* v = f.data();
        Index* out = order.data();
        Index* rk = rank.data();
        if constexpr (sizeof(T) == 1) {  // one pass: the pixels themselves, keys read from f
            // One pass, so no item is stored (a, b unused), nor keys.
            (void)keys;
            radix_sort_fixed<8, 8>(
                n, [](std::size_t i) { return i; }, [v](std::size_t p) { return v[p]; },
                [out, rk](std::size_t pos, std::size_t p) {
                    out[pos] = static_cast<Index>(p);
                    rk[p] = static_cast<Index>(pos);
                },
                static_cast<std::size_t*>(nullptr), static_cast<std::size_t*>(nullptr), count);
        } else {
            radix_sort_fixed<16, 8>(
                n,
                [v](std::size_t i) {
                    return static_cast<std::uint32_t>(v[i]) << 16 | static_cast<std::uint32_t>(i & 0xFFFF);
                },
                [](std::uint32_t k) { return k >> 16; },
                [out, rk](std::size_t pos, std::uint32_t k) {
                    const std::uint32_t p = k & 0xFFFF;
                    out[pos] = static_cast<Index>(p);
                    rk[p] = static_cast<Index>(pos);
                },
                keys.data(), static_cast<std::uint32_t*>(nullptr), count);
        }
        return true;
    } else {
        (void)order, (void)rank, (void)keys;
        return false;
    }
}

}  // namespace detail

}  // namespace pmt
