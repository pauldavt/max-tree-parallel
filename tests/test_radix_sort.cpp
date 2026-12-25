// Tests the radix sorts against std::stable_sort. parallel_radix_sort
// (common/parallel_radix_sort.hpp): both forms, keys of 1 to 128 bits
// (QuantileKey), sources that drop inputs, sizes around the chunk size, and
// several NUMA nodes. radix_sort (common/radix_sort.hpp): run-time and
// compile-time widths, stored items, keys with constant digits (skipped
// passes) and constant keys (no pass).

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <span>
#include <vector>

#include "pmt/common/parallel_radix_sort.hpp"
#include "pmt/common/radix_sort.hpp"
#include "pmt/partition/quantiles.hpp"
#include "pmt/parallel/numa.hpp"

// Unlike assert(), CHECK also runs in Release builds.
#define CHECK(cond)                                                          \
    do {                                                                     \
        if (!(cond)) {                                                       \
            std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__,     \
                         __LINE__, #cond);                                   \
            std::exit(1);                                                    \
        }                                                                    \
    } while (0)

namespace {

using namespace pmt;

struct Item {
    std::uint64_t key;
    std::uint32_t id;  // input position, to check stability
};

const std::size_t kSizes[] = {0, 1, 2, 1000, 65535, 65536, 65537, 200000};

// Span form: keys of key_bits bits (and higher bits the sort must ignore).
void test_span(std::mt19937_64& rng, const numa::Topology& topology) {
    for (std::size_t n : kSizes)
        for (int key_bits : {1, 5, 11, 12, 22, 23, 33, 64}) {
            std::vector<Item> data(n), tmp(n);
            for (std::size_t i = 0; i < n; ++i) data[i] = {rng() >> (rng() % 64), static_cast<std::uint32_t>(i)};
            const std::uint64_t mask = key_bits >= 64 ? ~std::uint64_t{0} : (std::uint64_t{1} << key_bits) - 1;
            auto expected = data;
            std::stable_sort(expected.begin(), expected.end(),
                             [mask](const Item& a, const Item& b) { return (a.key & mask) < (b.key & mask); });
            parallel_radix_sort(std::span<Item>(data), std::span<Item>(tmp),
                                [](const Item& x, int shift, int bits) {
                                    return static_cast<std::size_t>((x.key >> shift) & ((std::uint64_t{1} << bits) - 1));
                                },
                                key_bits, topology);
            for (std::size_t i = 0; i < n; ++i) CHECK(data[i].id == expected[i].id);
        }
}

// Source form: items made from inputs, every third input dropped.
void test_source(std::mt19937_64& rng, const numa::Topology& topology) {
    for (std::size_t n : kSizes) {
        std::vector<std::uint32_t> input(n);
        for (auto& x : input) x = static_cast<std::uint32_t>(rng());
        const std::uint32_t* in = input.data();
        auto source = [in](std::size_t begin, std::size_t end, auto&& emit) {
            for (std::size_t i = begin; i < end; ++i)
                if (i % 3 != 2) emit(Item{in[i], static_cast<std::uint32_t>(i)});
        };
        std::vector<Item> kept;
        for (std::size_t i = 0; i < n; ++i)
            if (i % 3 != 2) kept.push_back({in[i], static_cast<std::uint32_t>(i)});
        for (int key_bits : {11, 30, 32}) {  // one pass (odd), three passes (even and odd counts of bits)
            std::vector<Item> out(n), tmp(n);
            const std::uint64_t mask = (std::uint64_t{1} << key_bits) - 1;
            auto exp = kept;
            std::stable_sort(exp.begin(), exp.end(),
                             [mask](const Item& a, const Item& b) { return (a.key & mask) < (b.key & mask); });
            const std::size_t count = parallel_radix_sort(
                n, source,
                [](const Item& x, int shift, int bits) {
                    return static_cast<std::size_t>((x.key >> shift) & ((std::uint64_t{1} << bits) - 1));
                },
                key_bits, out.data(), tmp.data(), topology);
            CHECK(count == exp.size());
            for (std::size_t i = 0; i < count; ++i) CHECK(out[i].id == exp[i].id);
        }
    }
}

// Quantile keys: value and index as one number of up to 128 bits.
void test_quantile_keys(std::mt19937_64& rng, const numa::Topology& topology) {
    for (int value_bits : {16, 32, 64})
        for (int index_bits : {1, 20, 64}) {
            const detail::QuantileBits kb{value_bits, index_bits};
            const std::size_t n = 100000;
            std::vector<detail::QuantileKey> data(n), tmp(n);
            for (auto& x : data) {
                // few values (ties to be split by index), indices in range
                x.value = (rng() % 7) * (value_bits == 64 ? 0x9E3779B97F4A7C15ull : 1) & detail::low_mask(value_bits);
                x.index = rng() & detail::low_mask(index_bits);
            }
            auto expected = data;
            std::sort(expected.begin(), expected.end());
            parallel_radix_sort(std::span<detail::QuantileKey>(data), std::span<detail::QuantileKey>(tmp),
                                [kb](const detail::QuantileKey& x, int shift, int bits) {
                                    return static_cast<std::size_t>(kb.digit(x, shift, bits));
                                },
                                kb.total(), topology);
            CHECK(data == expected);
        }
}

// Sequential radix_sort: items (key, input position), emitted into an array.
template <int KeyBits, int DigitBits, bool Store>
void check_sequential(const std::vector<std::uint64_t>& keys, int key_bits, int max_digit_bits) {
    const std::size_t n = keys.size();
    const std::uint64_t mask = key_bits >= 64 ? ~std::uint64_t{0} : (std::uint64_t{1} << key_bits) - 1;
    std::vector<Item> expected(n);
    for (std::size_t i = 0; i < n; ++i) expected[i] = {keys[i], static_cast<std::uint32_t>(i)};
    std::stable_sort(expected.begin(), expected.end(),
                     [mask](const Item& x, const Item& y) { return (x.key & mask) < (y.key & mask); });
    std::vector<Item> out(n, Item{0, 0xFFFFFFFF}), a(n), b(n);
    std::vector<std::size_t> count;
    const std::uint64_t* k = keys.data();
    auto make = [k](std::size_t i) { return Item{k[i], static_cast<std::uint32_t>(i)}; };
    auto key = [mask](const Item& x) { return x.key & mask; };
    auto emit = [&out](std::size_t pos, const Item& x) { out[pos] = x; };
    if constexpr (KeyBits > 0)
        radix_sort_fixed<KeyBits, DigitBits, Store>(n, make, key, emit, a.data(), b.data(), count);
    else
        radix_sort(n, make, key, key_bits, max_digit_bits, emit, a.data(), b.data(), count);
    for (std::size_t i = 0; i < n; ++i) CHECK(out[i].id == expected[i].id);
}

void test_sequential(std::mt19937_64& rng) {
    for (std::size_t n : {std::size_t{0}, std::size_t{1}, std::size_t{2}, std::size_t{1000}, std::size_t{70000}}) {
        // random keys, keys with constant low and middle digits, constant keys
        for (int kind = 0; kind < 3; ++kind) {
            std::vector<std::uint64_t> keys(n);
            for (auto& x : keys) {
                x = rng();
                if (kind == 1) x = (x & 0xFF00FF0000000000ull) | 0x0000AB00CD00EF12ull;
                if (kind == 2) x = 0x123456789ABCDEFull;
            }
            for (int bits : {1, 8, 11, 12, 16, 23, 32, 40, 64})
                for (int digit : {4, 8, 11, 16}) check_sequential<0, 0, false>(keys, bits, digit);
            check_sequential<8, 8, false>(keys, 8, 8);
            check_sequential<16, 8, false>(keys, 16, 8);
            check_sequential<16, 8, true>(keys, 16, 8);
            check_sequential<32, 8, true>(keys, 32, 8);
            check_sequential<64, 8, false>(keys, 64, 8);
            check_sequential<64, 8, true>(keys, 64, 8);
            check_sequential<24, 11, false>(keys, 24, 11);
        }
    }
}

}  // namespace

int main() {
    std::mt19937_64 rng(7);
    test_sequential(rng);
    for (std::size_t nodes : {std::size_t{1}, std::size_t{3}}) {
        const auto topology = numa::Topology::virtual_nodes(nodes);
        test_span(rng, *topology);
        test_source(rng, *topology);
        test_quantile_keys(rng, *topology);
    }
    std::printf("all radix sort tests passed\n");
    return EXIT_SUCCESS;
}
