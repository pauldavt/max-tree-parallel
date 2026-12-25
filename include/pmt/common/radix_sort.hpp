#pragma once

// Stable sequential LSD radix sort, generic over the items, their keys and
// the output; for one thread's work (a tile, a part). The parallel version
// is parallel_radix_sort.hpp.
//
// radix_sort(n, make, key, key_bits, max_digit_bits, emit, a, b, count), or
// radix_sort_fixed<KeyBits, DigitBits>(n, make, key, emit, a, b, count) when
// the widths are known at compile time (constant shifts, unrolled passes):
// - make(i) gives the item of input i in [0, n). It is called twice per
//   input (counting, then the first scatter) and must give the same item;
//   items are only stored between passes, so making them costs no pass.
// - key(x): an unsigned integer of at most 64 bits; the sort is on its low
//   key_bits bits, in digits of at most max_digit_bits bits (at most 16).
// - emit(pos, x): x is the item of rank pos. The last pass calls it, so the
//   output can be anything (an array of a field of the items, ranks, ...).
//
// One counting pass makes the histograms of all digits; a digit equal for
// every item is skipped (with none left, emit(i, make(i)) in input order).
// The first scatter makes the items, middle ones move them between a and b,
// the last one emits. a: room for n items if two or more passes remain; b:
// if three or more. count: scratch for the histograms, of an unsigned type
// that holds n (std::uint32_t for small sorts keeps them compact).
//
// Users: tile/sort.hpp (pixels by value), part_trees/edge_sort.hpp (a part's
// edges).

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>

namespace pmt {

// Passes needed for key_bits bits in digits of at most max_digit_bits bits.
constexpr int radix_sort_passes(int key_bits, int max_digit_bits) {
    key_bits = std::max(1, key_bits);
    return (key_bits + max_digit_bits - 1) / max_digit_bits;
}

namespace detail {

// The sort; kKeyBits > 0: key and digit widths fixed at compile time
// (kKeyBits, kDigitBits), so every shift and mask is a constant; else
// key_bits and max_digit_bits.
template <int kKeyBits, int kDigitBits, bool kStore, class Item, class Make, class Key, class Emit, class Count>
void radix_sort_impl(std::size_t n, Make& make_input, Key& key, int key_bits, int max_digit_bits, Emit& emit,
                     Item* a, Item* b, std::vector<Count>& count) {
    if (n == 0) return;
    constexpr bool kFixed = kKeyBits > 0;
    constexpr int kPasses = kFixed ? radix_sort_passes(kKeyBits, kDigitBits) : 0;
    key_bits = kFixed ? kKeyBits : std::max(1, key_bits);
    const int passes = kFixed ? kPasses : radix_sort_passes(key_bits, max_digit_bits);
    const int width = (key_bits + passes - 1) / passes;
    const std::size_t buckets = std::size_t{1} << width;
    const std::uint64_t mask = buckets - 1;
    // kStore: the counting pass stores the items in b, and later passes read
    // them there instead of making them again (for items costly to make).
    const auto make = [&make_input, b](std::size_t i) {
        if constexpr (kStore) {
            (void)make_input;
            return b[i];
        } else {
            (void)b;
            return make_input(i);
        }
    };
    // By value: the counters may have the type of mask, so a reference would
    // be reloaded after every count.
    const auto digit = [key, width, mask](Item x, int p) {  // by value: keeps x in registers
        return static_cast<std::size_t>((static_cast<std::uint64_t>(key(x)) >> (p * width)) & mask);
    };

    // Histograms of all digits in one pass, unrolled over the passes. With
    // fixed widths and few buckets, on the stack (the compiler then knows no
    // other store touches them).
    constexpr std::size_t kLocal = kFixed ? static_cast<std::size_t>(kPasses) << ((kKeyBits + kPasses - 1) / std::max(1, kPasses)) : 0;
    std::array<Count, (kLocal <= 4096 ? kLocal : 0)> local{};
    Count* c0;
    if constexpr (kLocal > 0 && kLocal <= 4096) {
        c0 = local.data();
    } else {
        count.assign(static_cast<std::size_t>(passes) * buckets, 0);
        c0 = count.data();
    }
    const auto count_all = [&]<int P>() {
        for (std::size_t i = 0; i < n; ++i) {
            std::uint64_t k;
            if constexpr (kStore) {
                const Item x = make_input(i);
                b[i] = x;
                k = static_cast<std::uint64_t>(key(x));
            } else {
                k = static_cast<std::uint64_t>(key(make(i)));
            }
            [&]<int... p>(std::integer_sequence<int, p...>) {
                ((++c0[static_cast<std::size_t>(p) * buckets + ((k >> (p * width)) & mask)]), ...);
            }(std::make_integer_sequence<int, P>{});
        }
    };
    if constexpr (kFixed) {
        count_all.template operator()<kPasses>();
    } else {
        switch (passes) {
            case 1: count_all.template operator()<1>(); break;
            case 2: count_all.template operator()<2>(); break;
            case 3: count_all.template operator()<3>(); break;
            case 4: count_all.template operator()<4>(); break;
            case 5: count_all.template operator()<5>(); break;
            case 6: count_all.template operator()<6>(); break;
            default:
                static_assert(!kStore, "stored items only with fixed widths");
                for (std::size_t i = 0; i < n; ++i) {
                    const std::uint64_t k = static_cast<std::uint64_t>(key(make(i)));
                    for (int p = 0; p < passes; ++p)
                        ++c0[static_cast<std::size_t>(p) * buckets + ((k >> (p * width)) & mask)];
                }
        }
    }
    // Passes whose digit varies; their histograms become start positions.
    std::array<bool, 64> active{};
    int n_active = 0;
    const Item first = make(0);
    for (int p = 0; p < passes; ++p) {
        Count* c = c0 + static_cast<std::size_t>(p) * buckets;
        if (c[digit(first, p)] == n) continue;
        active[static_cast<std::size_t>(p)] = true;
        ++n_active;
        std::exclusive_scan(c, c + buckets, c, Count{0});
    }
    if (n_active == 0) {
        for (std::size_t i = 0; i < n; ++i) emit(i, make(i));
        return;
    }
    // The scatters, in increasing pass order: the first makes the items, the
    // last emits, middle ones move them between a and b. pass: an int, or an
    // integral_constant when the widths are fixed (constant shifts).
    Item* src = a;
    Item* dst = b;
    int done = 0;
    const auto scatter = [&](auto pass) {
        const int p = pass;
        Count* c = c0 + static_cast<std::size_t>(p) * buckets;
        const bool is_first = done == 0, is_last = done + 1 == n_active;
        ++done;
        if (is_first) {
            // make(i) twice rather than a named item: the compiler merges the
            // two, where a named item can be kept on the stack.
            if (is_last) {
                for (std::size_t i = 0; i < n; ++i) {
                    const std::size_t d = digit(make(i), p);
                    emit(c[d]++, make(i));
                }
            } else {
                for (std::size_t i = 0; i < n; ++i) {
                    const std::size_t d = digit(make(i), p);
                    a[c[d]++] = make(i);
                }
            }
        } else if (is_last) {
            for (std::size_t i = 0; i < n; ++i) emit(c[digit(src[i], p)]++, src[i]);
        } else {
            for (std::size_t i = 0; i < n; ++i) dst[c[digit(src[i], p)]++] = src[i];
            std::swap(src, dst);
        }
    };
    if constexpr (kFixed) {
        [&]<int... p>(std::integer_sequence<int, p...>) {
            ((active[p] ? scatter(std::integral_constant<int, p>{}) : void()), ...);
        }(std::make_integer_sequence<int, kPasses>{});
    } else {
        if (passes == 1) {
            scatter(std::integral_constant<int, 0>{});  // constant shift
        } else {
            for (int p = 0; p < passes; ++p)
                if (active[static_cast<std::size_t>(p)]) scatter(p);
        }
    }
}

}  // namespace detail

// Key and digit widths at run time (key_bits, digits of at most
// max_digit_bits bits).
template <class Item, class Make, class Key, class Emit, class Count>
void radix_sort(std::size_t n, Make&& make, Key&& key, int key_bits, int max_digit_bits, Emit&& emit, Item* a,
                Item* b, std::vector<Count>& count) {
    detail::radix_sort_impl<0, 0, false>(n, make, key, key_bits, max_digit_bits, emit, a, b, count);
}

// Key and digit widths at compile time: KeyBits bits in digits of at most
// DigitBits bits; every shift and mask is a constant. StoreItems: the
// counting pass stores the items in b (room for n items), so make is called
// once per input; for items costly to make (b is then needed even for one or
// two passes).
template <int KeyBits, int DigitBits, bool StoreItems = false, class Item, class Make, class Key, class Emit,
          class Count>
void radix_sort_fixed(std::size_t n, Make&& make, Key&& key, Emit&& emit, Item* a, Item* b,
                      std::vector<Count>& count) {
    static_assert(KeyBits >= 1 && KeyBits <= 64 && DigitBits >= 1 && DigitBits <= 16);
    detail::radix_sort_impl<KeyBits, DigitBits, StoreItems>(n, make, key, KeyBits, DigitBits, emit, a, b, count);
}

}  // namespace pmt
