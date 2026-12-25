#pragma once

// SelectMoveBlocks: an iterative filter over a Blocks<T> in which every
// item is dropped, kept in the blocks (as by Blocks::select), or moved to a
// second, contiguous array. iterate(f, compact) calls f(item, out) once per
// item, in parallel, and acts on its result:
//
//   remove               the item is dropped
//   copy_to_first_array  out stays in the blocks (replacing the item)
//   copy_to_second_array out is appended to `compact`
//
// Both outputs keep the order of the items. The kept items become the
// blocks' items for the next call; the moved ones are written to compact[0,
// returned count), contiguous, so a caller that calls iterate once per round
// with compact advanced by the count gets one contiguous list per round (the
// tree contraction: the nodes it removes in each round).
//
// Per partition (one task, as Blocks::select), the items go through a buffer
// of one block of the calling thread: kept ones from its front, moved ones
// from its back, then the kept ones into the partition's first slot (where
// they fit, as in select) followed by the moved ones. Then the moved counts
// of the partitions are summed (one entry per partition, on one thread) and
// every partition copies its moved items to their place in compact, in
// parallel; last the blocks are regrouped as by select. Each partition runs
// on the node of its slots, so the moved items are read on that node.

#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

#include "pmt/parallel/blocks.hpp"
#include "pmt/parallel/numa.hpp"

namespace pmt {

template <typename T>
class SelectMoveBlocks {
    static_assert(std::is_trivially_copyable_v<T>, "SelectMoveBlocks: T must be trivially copyable");

public:
    static constexpr std::uint8_t remove = 0;
    static constexpr std::uint8_t copy_to_first_array = 1;
    static constexpr std::uint8_t copy_to_second_array = 2;

    // As Blocks: the items are data, which must outlive this object.
    explicit SelectMoveBlocks(std::span<T> data, std::size_t block_size = Blocks<T>::default_block_size,
                              std::shared_ptr<const numa::Topology> topology = numa::Topology::system())
        : blocks_(data, block_size, std::move(topology)) {}

    // The blocks: parallel_for, parallel_for_blocks, select, select_positions.
    Blocks<T>& blocks() noexcept { return blocks_; }
    const Blocks<T>& blocks() const noexcept { return blocks_; }

    // Number of items.
    std::size_t length() const noexcept { return blocks_.item_count(); }

    // f(const T& item, T& out) -> remove, copy_to_first_array or
    // copy_to_second_array (see the top of this file), called concurrently.
    // compact must have room for every item moved. Returns the number moved.
    template <typename F>
    std::size_t iterate(F&& f, T* compact) {
        Blocks<T>& b = blocks_;
        const std::size_t partitions = b.partition_count();
        moved_.assign(partitions + 1, 0);
        const std::size_t capacity = b.block_size_;
        b.for_each_partition([&](std::size_t p) {
            static thread_local std::vector<T> buffer;
            if (buffer.size() < capacity) buffer.resize(capacity);
            T* front = buffer.data();
            T* back = buffer.data() + capacity;
            const std::size_t first_block = b.partitions_[p];
            for (std::size_t k = first_block; k != b.partitions_[p + 1]; ++k)
                split_block(b.ranges_[k], front, back, f);
            const std::size_t kept = static_cast<std::size_t>(front - buffer.data());
            const std::size_t moved = static_cast<std::size_t>(buffer.data() + capacity - back);
            T* out = b.ranges_[first_block].first;  // the partition fits in this slot
            for (std::size_t j = 0; j < kept; ++j) out[j] = buffer[j];
            for (std::size_t j = 0; j < moved; ++j) out[kept + j] = buffer[capacity - 1 - j];  // in order
            b.ranges_[first_block].last = out + kept;
            moved_[p + 1] = moved;
        });
        for (std::size_t p = 0; p < partitions; ++p) moved_[p + 1] += moved_[p];
        const std::size_t total = moved_[partitions];
        if (total > 0) {
            b.for_each_partition([&](std::size_t p) {
                const T* from = b.ranges_[b.partitions_[p]].last;  // the moved items follow the kept ones
                T* to = compact + moved_[p];
                for (std::size_t j = 0, m = moved_[p + 1] - moved_[p]; j < m; ++j) to[j] = from[j];
            });
        }
        b.regroup();
        return total;
    }

private:
    template <typename F>
    PMT_NOINLINE static void split_block(Range<T> block, T*& front, T*& back, F& f) {
        for (const T& item : block) {
            T out{};
            switch (f(item, out)) {
                case copy_to_first_array: *front++ = out; break;
                case copy_to_second_array: *--back = out; break;
                default: break;
            }
        }
    }

    Blocks<T> blocks_;
    std::vector<std::size_t> moved_;  // per partition: moved items before it (after the sum)
};

}  // namespace pmt
