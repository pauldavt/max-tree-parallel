#pragma once

// Random values for parallel code.
//
// Random is a counter-based generator: value i of a stream is a hash of
// (seed, stream, i), so values can be drawn in any order, by any thread, and
// the result never depends on the thread count or the scheduling. The hash is
// the SplitMix64 finalizer of key + i * gamma (the SplitMix64 sequence, which
// passes BigCrush), with the key itself a hash of the seed and the stream.
// SplitMix64: G. L. Steele, D. Lea and C. H. Flood, "Fast splittable
// pseudorandom number generators", OOPSLA 2014; the constants are those of
// S. Vigna's public-domain splitmix64.c.
//
// The conversions below take raw 64-bit words, so they work with any source
// of random bits (Random::bits, std::mt19937_64, ...):
//   uniform_below(bits, n)  an integer in [0, n) (multiply-shift, bias at most
//                           n / 2^64, no rejection)
//   uniform_01(bits)        a double in [0, 1), 53 random bits
//   normal_pair(b0, b1)     two independent standard normal doubles (polar
//                           method)
// Random::engine() (a RandomEngine) adapts a stream to
// std::uniform_random_bit_generator, for standard algorithms such as
// std::shuffle.

#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>

namespace pmt {

// The SplitMix64 finalizer: a bijection of 64-bit words that mixes every bit.
constexpr std::uint64_t mix64(std::uint64_t x) {
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9u;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebu;
    return x ^ (x >> 31);
}

// The high 64 bits of a * b, without a 128-bit type.
constexpr std::uint64_t mul_high64(std::uint64_t a, std::uint64_t b) {
    const std::uint64_t a_lo = a & 0xFFFFFFFFu, a_hi = a >> 32, b_lo = b & 0xFFFFFFFFu, b_hi = b >> 32;
    const std::uint64_t lo_lo = a_lo * b_lo, hi_lo = a_hi * b_lo, lo_hi = a_lo * b_hi, hi_hi = a_hi * b_hi;
    const std::uint64_t mid = (lo_lo >> 32) + (hi_lo & 0xFFFFFFFFu) + lo_hi;
    return hi_hi + (hi_lo >> 32) + (mid >> 32);
}

// An integer in [0, n) from 64 random bits (0 if n == 0).
constexpr std::uint64_t uniform_below(std::uint64_t bits, std::uint64_t n) { return mul_high64(bits, n); }

// A double in [0, 1) from 64 random bits (the top 53 bits).
constexpr double uniform_01(std::uint64_t bits) { return static_cast<double>(bits >> 11) * 0x1.0p-53; }

// Two independent standard normal values from 128 random bits (Marsaglia's
// polar method: a point uniform in the unit disc, scaled). A point outside
// the disc (probability 1 - pi/4) is redrawn from the words rehashed, so the
// result depends on the two words alone.
inline std::pair<double, double> normal_pair(std::uint64_t bits0, std::uint64_t bits1) {
    for (;;) {
        const double u = 2.0 * uniform_01(bits0) - 1.0, v = 2.0 * uniform_01(bits1) - 1.0;
        const double s = u * u + v * v;
        if (s > 0.0 && s < 1.0) {
            const double f = std::sqrt(-2.0 * std::log(s) / s);
            return {u * f, v * f};
        }
        bits0 = mix64(bits0 + 0x9e3779b97f4a7c15u);
        bits1 = mix64(bits1 + 0x632be59bd9b4e019u);
    }
}

class RandomEngine;

class Random {
public:
    static constexpr std::uint64_t kGamma = 0x9e3779b97f4a7c15u;

    constexpr explicit Random(std::uint64_t seed, std::uint64_t stream = 0)
        : key_(mix64(mix64(seed) + mix64(stream ^ 0x5851f42d4c957f2du))) {}

    // Value i of the stream: 64 random bits.
    constexpr std::uint64_t bits(std::uint64_t i) const { return mix64(key_ + (i + 1) * kGamma); }
    // An integer in [0, n).
    constexpr std::uint64_t below(std::uint64_t i, std::uint64_t n) const { return uniform_below(bits(i), n); }
    // A double in [0, 1).
    constexpr double uniform(std::uint64_t i) const { return uniform_01(bits(i)); }
    // Pair i of standard normal values (from values 2i and 2i + 1).
    std::pair<double, double> normal(std::uint64_t i) const { return normal_pair(bits(2 * i), bits(2 * i + 1)); }

    // Values first, first + 1, ... as a std::uniform_random_bit_generator.
    constexpr RandomEngine engine(std::uint64_t first = 0) const;

private:
    std::uint64_t key_;
};

class RandomEngine {
public:
    using result_type = std::uint64_t;
    constexpr RandomEngine(const Random& random, std::uint64_t first) : random_(random), next_(first) {}
    static constexpr result_type min() { return 0; }
    static constexpr result_type max() { return std::numeric_limits<result_type>::max(); }
    constexpr result_type operator()() { return random_.bits(next_++); }

private:
    Random random_;
    std::uint64_t next_;
};

constexpr RandomEngine Random::engine(std::uint64_t first) const { return RandomEngine(*this, first); }

}  // namespace pmt
