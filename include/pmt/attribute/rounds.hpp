#pragma once

// The random hash of the round-based tree contraction (contraction.hpp),
// redrawn every round.

#include <limits>
#include <random>
#include <type_traits>

namespace pmt::detail {

// A multiply-shift hash of node numbers in words of type U (unsigned, at
// least 32 bits: the index type, or 32 bits for smaller indices), redrawn
// every round (fixed seed, so runs are reproducible): top(v, bits) is the top
// `bits` bits of a (v + 1) + b mod 2^w, with a odd. v + 1 must not wrap
// (v < 2^w - 1). Two words per round, drawn on one thread from a sequential
// generator.
template <class U>
class RoundHash {
    static_assert(std::is_unsigned_v<U> && std::numeric_limits<U>::digits >= 32);

public:
    void next() {
        a_ = static_cast<U>(rng_()) | U{1};
        b_ = static_cast<U>(rng_());
    }
    U top(U v, int bits) const {
        return static_cast<U>(a_ * static_cast<U>(v + 1) + b_) >> (std::numeric_limits<U>::digits - bits);
    }

private:
    std::mt19937_64 rng_{0x9e3779b97f4a7c15u};
    U a_ = 1, b_ = 0;
};

}  // namespace pmt::detail
