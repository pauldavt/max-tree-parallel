#pragma once

// Stable parallel LSD radix sort, generic over the items and their keys.
//
// Each pass sorts on the next digit (up to 11 bits) of the key: a histogram
// of the digit per chunk of 2^16 items, offsets in (digit, chunk) order (in
// parallel over groups of digits: at 2^28 items the table has 4M entries,
// over 30 ms per pass on one thread), then each chunk scatters its items in
// order (no atomics). Chunks run through
// numa::Topology::parallel_for.
//
// Nearly sorted keys (the parents of chains, as max-trees of flat regions
// and slopes have) send consecutive items to consecutive digits, so all
// write positions of a chunk advance in lock-step, their lines evict each
// other before they are full and are fetched several times: such sorts took
// up to 10 times as long as on random keys. The histogram pass counts the
// steps of 1 to 4 digits between consecutive items of each chunk; where
// more than 1 in 8 are, the chunk's scatter is write-combining (items of 64
// / k bytes, k = 1, 2, 4, ..., and at least 64 digits): each digit gathers
// a cache line of items in a buffer of the thread (one line per digit, 128
// KiB at 2^11 digits), written out when full. Other chunks scatter directly
// (the buffers cost about half as much again on random keys).
//
// The key is read through digit(x, shift, bits): bits [shift, shift + bits)
// of x's key, for keys of any width (also wider than 64 bits); shift + bits
// never exceeds key_bits, so bits above the key are never read.
//
// Two forms:
// - parallel_radix_sort(n, source, digit, key_bits, out, tmp): the items come
//   from source(begin, end, emit), which calls emit(x) for the items made
//   from inputs [begin, end) of [0, n), the same ones in the same order on
//   every call (the first pass calls it twice: count, then scatter). This
//   fuses making the items into the first pass, and may drop inputs.
// - parallel_radix_sort(data, tmp, digit, key_bits): sorts a span in place.
//
// Users: sort_edges (attribute/edges.hpp), the sampled quantiles
// (partition/quantiles.hpp).

#include <algorithm>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

#include "pmt/common/buffer.hpp"
#include "pmt/parallel/numa.hpp"

namespace pmt {

namespace detail {

constexpr std::size_t kRadixChunk = std::size_t{1} << 16;
constexpr int kRadixMaxDigitBits = 11;
constexpr std::size_t kRadixDigitGroup = 8;  // digits per task in the offset passes (a cache line per chunk)
constexpr std::size_t kRadixSerialOffsets = std::size_t{1} << 16;  // table entries below which one thread computes the offsets
constexpr std::size_t kRadixLine = 64;  // bytes per write-combining buffer of a digit (a cache line)
constexpr std::size_t kRadixCombineDigits = 64;  // digits from which the scatter may be write-combining
constexpr std::size_t kRadixLockStep = 8;        // a step of 1 to this many digits to the next item counts as sorted
constexpr std::size_t kRadixCombineShare = 32;   // write-combining if more than 1 in this many steps count

// Items per write-combining line, or 0 if T does not fill lines exactly.
template <class T>
constexpr std::size_t radix_line_items() {
    return sizeof(T) < kRadixLine && kRadixLine % sizeof(T) == 0 ? kRadixLine / sizeof(T) : 0;
}

// One chunk's write-combining scatter: emits its items through for_items,
// each to dst[o[digit]++], a line of items per digit at a time (L items; o:
// the chunk's offsets). Items in line positions: item at position q of dst
// goes to slot q % L of its digit's line, so a full line is written as one
// aligned block of dst (aligned to L items).
template <std::size_t L, class T, class ForItems, class DigitOf>
void radix_scatter_combined(std::size_t radix, std::size_t* o, T* dst, ForItems&& for_items, DigitOf&& digit_of) {
    static_assert((L & (L - 1)) == 0);
    // Per thread, kept from call to call (at most 2^11 lines: 128 KiB).
    static thread_local std::vector<T> lines;
    static thread_local std::vector<std::size_t> pending;  // per digit: first position not yet written
    if (lines.size() < radix * L) lines.resize(radix * L);
    if (pending.size() < radix) pending.resize(radix);
    T* buf = lines.data();
    std::size_t* first = pending.data();
    std::copy(o, o + radix, first);
    for_items([&](const T& x) {
        const std::size_t d = digit_of(x);
        const std::size_t pos = o[d]++;
        T* line = buf + d * L;
        line[pos & (L - 1)] = x;
        if (((pos + 1) & (L - 1)) == 0) {
            const std::size_t f = first[d];
            std::copy(line + (f & (L - 1)), line + L, dst + f);
            first[d] = pos + 1;
        }
    });
    for (std::size_t d = 0; d < radix; ++d) {
        const std::size_t f = first[d], e = o[d];
        if (f < e) {
            const T* line = buf + d * L + (f & (L - 1));
            std::copy(line, line + (e - f), dst + f);
        }
    }
}

// Passes and digit width for keys of key_bits bits (at least one pass).
inline std::pair<int, int> parallel_radix_plan(int key_bits) {
    key_bits = std::max(1, key_bits);
    const int passes = (key_bits + kRadixMaxDigitBits - 1) / kRadixMaxDigitBits;
    return {passes, (key_bits + passes - 1) / passes};
}

// The passes: the first reads `source` over n inputs and writes `first`,
// later ones alternate between `first` and `second`. Returns the item count;
// the items end in `first` if the number of passes is odd, else in `second`.
template <class T, class Source, class Digit>
std::size_t parallel_radix_sort_passes(std::size_t n, Source& source, Digit& digit, int key_bits, T* first, T* second,
                              const numa::Topology& topology) {
    const auto [passes, digit_bits] = parallel_radix_plan(key_bits);
    Buffer<std::size_t> offset;  // per chunk, per digit: counts, then offsets
    std::vector<std::size_t> digit_start;  // per digit: its first position
    std::vector<unsigned char> combine;    // per chunk: write-combining scatter (nearly sorted digits)
    const T* src = nullptr;
    T* dst = first;
    std::size_t count = n;  // inputs of the first pass, then items
    for (int pass = 0; pass < passes; ++pass) {
        const int shift = pass * digit_bits;
        const int bits = std::min(digit_bits, std::max(1, key_bits) - shift);  // the last digit may be narrower
        const std::size_t radix = std::size_t{1} << bits;
        const std::size_t chunks = (count + kRadixChunk - 1) / kRadixChunk;
        const auto for_items = [&](std::size_t c, auto&& f) {
            const std::size_t begin = c * kRadixChunk, end = std::min(count, begin + kRadixChunk);
            if (pass == 0) {
                source(begin, end, f);
            } else {
                for (std::size_t i = begin; i < end; ++i) f(src[i]);
            }
        };
        offset.resize(chunks * radix);
        constexpr std::size_t kLine = radix_line_items<T>();
        const bool may_combine = kLine > 0 && radix >= kRadixCombineDigits;
        combine.assign(may_combine ? chunks : 0, 0);
        topology.parallel_for(chunks, [&](std::size_t c) {
            std::size_t* h = offset.data() + c * radix;
            std::fill(h, h + radix, std::size_t{0});
            if (may_combine) {
                // Steps of 1 to 4 digits from one item to the next: nearly
                // sorted keys (lock-step writes), rare for other keys.
                std::size_t prev = 0, steps = 0, items = 0;
                for_items(c, [&](const T& x) {
                    const std::size_t d = static_cast<std::size_t>(digit(x, shift, bits));
                    ++h[d];
                    steps += ((d - prev - 1) & (radix - 1)) < kRadixLockStep;
                    prev = d;
                    ++items;
                });
                combine[c] = steps * kRadixCombineShare > items;
            } else {
                for_items(c, [&](const T& x) { ++h[digit(x, shift, bits)]; });
            }
        });
        // Offsets in (digit, chunk) order, in parallel over groups of digits:
        // the digits' totals, their starts (one thread: at most 2^11 digits),
        // then each digit's offsets chunk by chunk.
        const std::size_t groups = (radix + kRadixDigitGroup - 1) / kRadixDigitGroup;
        const bool serial = chunks * radix < kRadixSerialOffsets;
        const auto for_groups = [&](auto&& f) {
            if (serial) {
                for (std::size_t g = 0; g < groups; ++g) f(g);
            } else {
                topology.parallel_for(groups, f);
            }
        };
        digit_start.resize(radix);
        for_groups([&](std::size_t g) {
            const std::size_t d0 = g * kRadixDigitGroup, d1 = std::min(radix, d0 + kRadixDigitGroup);
            std::fill(digit_start.data() + d0, digit_start.data() + d1, std::size_t{0});
            for (std::size_t c = 0; c < chunks; ++c) {
                const std::size_t* h = offset.data() + c * radix;
                for (std::size_t d = d0; d < d1; ++d) digit_start[d] += h[d];
            }
        });
        std::size_t sum = 0;
        for (std::size_t d = 0; d < radix; ++d) {
            const std::size_t k = digit_start[d];
            digit_start[d] = sum;
            sum += k;
        }
        for_groups([&](std::size_t g) {
            const std::size_t d0 = g * kRadixDigitGroup, d1 = std::min(radix, d0 + kRadixDigitGroup);
            std::size_t next[kRadixDigitGroup];
            std::copy(digit_start.data() + d0, digit_start.data() + d1, next);
            for (std::size_t c = 0; c < chunks; ++c) {
                std::size_t* h = offset.data() + c * radix;
                for (std::size_t d = d0; d < d1; ++d) {
                    const std::size_t k = h[d];
                    h[d] = next[d - d0];
                    next[d - d0] += k;
                }
            }
        });
        topology.parallel_for(chunks, [&](std::size_t c) {
            std::size_t* o = offset.data() + c * radix;
            if constexpr (kLine > 0) {
                if (may_combine && combine[c]) {
                    radix_scatter_combined<kLine>(
                        radix, o, dst, [&](auto&& f) { for_items(c, f); },
                        [&](const T& x) { return static_cast<std::size_t>(digit(x, shift, bits)); });
                    return;
                }
            }
            for_items(c, [&](const T& x) { dst[o[digit(x, shift, bits)]++] = x; });
        });
        count = sum;
        src = dst;
        dst = dst == first ? second : first;
    }
    return count;
}

}  // namespace detail

// Sorts the items of source (see above) by the low key_bits bits of their
// key into out, stably; tmp: scratch. out and tmp hold at least as many
// items as source makes (at most n if it makes one per input). Returns the
// number of items.
template <class T, class Source, class Digit>
std::size_t parallel_radix_sort(std::size_t n, Source&& source, Digit&& digit, int key_bits, T* out, T* tmp,
                                const numa::Topology& topology = *numa::Topology::system()) {
    if (n == 0) return 0;
    const int passes = detail::parallel_radix_plan(key_bits).first;
    // The last pass writes `first` if the number of passes is odd.
    return passes % 2 ? detail::parallel_radix_sort_passes(n, source, digit, key_bits, out, tmp, topology)
                      : detail::parallel_radix_sort_passes(n, source, digit, key_bits, tmp, out, topology);
}

// Sorts data in place by the low key_bits bits of the key, stably; tmp:
// scratch of at least data.size() items.
template <class T, class Digit>
void parallel_radix_sort(std::span<T> data, std::span<T> tmp, Digit&& digit, int key_bits,
                         const numa::Topology& topology = *numa::Topology::system()) {
    const std::size_t n = data.size();
    if (n == 0) return;
    const T* in = data.data();
    auto source = [in](std::size_t begin, std::size_t end, auto&& emit) {
        for (std::size_t i = begin; i < end; ++i) emit(in[i]);
    };
    // The first pass reads data, so it writes tmp; an odd number of passes
    // then ends in tmp and is copied back.
    const int passes = detail::parallel_radix_plan(key_bits).first;
    detail::parallel_radix_sort_passes(n, source, digit, key_bits, tmp.data(), data.data(), topology);
    if (passes % 2) {
        const std::size_t chunks = (n + detail::kRadixChunk - 1) / detail::kRadixChunk;
        topology.parallel_for(chunks, [&](std::size_t c) {
            const std::size_t begin = c * detail::kRadixChunk, end = std::min(n, begin + detail::kRadixChunk);
            std::copy(tmp.data() + begin, tmp.data() + end, data.data() + begin);
        });
    }
}

}  // namespace pmt
