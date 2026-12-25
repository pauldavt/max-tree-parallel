#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace pmt {

// Max-heap of distinct integers in [0, capacity): a hierarchy of 64-bit
// occupancy words (one bit per element, then one bit per non-empty word, ...).
// For 2^16 elements that is 8 KiB + 128 B + 8 B, so it stays in L1 cache.
// The maximum is cached. Starts and ends
// empty, so it can be reused without clearing.
//
// The template parameter L of State's insert/pop_max/empty fixes the number of
// levels at compile time so the level loops unroll; L = 0 uses levels(). Every
// capacity up to 2^18 is stored with exactly kFixedLevels = 3 levels.
class RankQueue {
public:
    static constexpr std::size_t kFixedLevels = 3;
    static constexpr std::size_t kFixedCapacity = std::size_t{1} << 18;

    explicit RankQueue(std::size_t capacity = 0) { reserve(capacity); }

    void reserve(std::size_t capacity) {
        capacity = std::max(capacity, kFixedCapacity);
        if (capacity <= capacity_) return;
        std::array<std::size_t, kMaxLevels> words{};
        std::size_t total = 0;
        std::size_t levels = 0;
        for (std::size_t n = capacity;;) {
            if (levels == kMaxLevels) throw std::invalid_argument("RankQueue: capacity too large");
            n = (n + 63) / 64;
            words[levels++] = n;
            total += n;
            if (n == 1) break;
        }
        buffer_.assign(total, 0);
        state_ = State{};
        state_.levels = levels;
        for (std::size_t l = 0, offset = 0; l < levels; offset += words[l++]) state_.level[l] = buffer_.data() + offset;
        capacity_ = capacity;
    }

    [[nodiscard]] std::size_t levels() const { return state_.levels; }

    // The queue's working state. Hot loops copy it into a local, so that the
    // compiler keeps it in registers: `top` (a 64-bit integer) could otherwise
    // alias every store into the 64-bit occupancy words and be reloaded after
    // each one. Copy it back with set_state when done.
    struct State {
        std::array<std::uint64_t*, 6> level{};
        std::size_t levels = 0;
        std::size_t top = 0;  // largest element, 0 when empty

        template <std::size_t L = 0>
        [[nodiscard]] std::size_t n_levels() const {
            if constexpr (L == 0) return levels;
            else return L;
        }

        template <std::size_t L = 0>
        [[nodiscard]] bool empty() const {
            return level[n_levels<L>() - 1][0] == 0;
        }

        // Sets r's bit on every level, without testing whether the upper
        // levels already mark its word (setting a set bit changes nothing).
        // Testing saves stores but costs a branch, mispredicted often when
        // the queue is sparse: on noise the flooding took 0.8-0.9 of the time
        // without it (2D, 3D 6-connectivity), and the same elsewhere.
        template <std::size_t L = 0>
        void insert(std::size_t r) {
            top = std::max(top, r);
            for (std::size_t l = 0; l < n_levels<L>(); ++l, r >>= 6) level[l][r >> 6] |= std::uint64_t{1} << (r & 63);
        }

        // Removes and returns the largest element; the queue must not be empty.
        // The new maximum is found below the lowest level whose word stays
        // non-empty; usually that is level 0, which costs one countl_zero.
        template <std::size_t L = 0>
        std::size_t pop_max() {
            const std::size_t result = top;
            std::size_t r = top;
            for (std::size_t l = 0; l < n_levels<L>(); ++l) {
                std::uint64_t& w = level[l][r >> 6];
                w &= ~(std::uint64_t{1} << (r & 63));
                r >>= 6;
                if (w != 0) {
                    for (std::size_t m = l + 1; m-- > 0;)  // descend from level l
                        r = (r << 6) | static_cast<std::size_t>(63 - std::countl_zero(level[m][r]));
                    top = r;
                    return result;
                }
            }
            top = 0;  // now empty
            return result;
        }
    };

    [[nodiscard]] const State& state() const { return state_; }
    void set_state(const State& s) { state_ = s; }

    [[nodiscard]] bool empty() const { return state_.empty(); }
    void insert(std::size_t r) { state_.insert(r); }
    // Largest element; the queue must not be empty. Cached, so O(1).
    [[nodiscard]] std::size_t top() const { return state_.top; }
    std::size_t pop_max() { return state_.pop_max(); }

private:
    static constexpr std::size_t kMaxLevels = 6;  // up to 2^36 elements

    std::vector<std::uint64_t> buffer_;
    State state_;
    std::size_t capacity_ = 0;
};

}  // namespace pmt
