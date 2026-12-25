#pragma once

#include <algorithm>
#include <cstddef>
#include <memory>
#include <ranges>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "pmt/parallel/numa.hpp"

// Keeps a hot loop in its own function, where the compiler has all registers
// for it, instead of being inlined into the loop body.
#if defined(_MSC_VER)
#define PMT_NOINLINE __declspec(noinline)
#else
#define PMT_NOINLINE __attribute__((noinline))
#endif

namespace pmt {

// A half-open range [first, last) of contiguous elements.
template <typename T>
struct Range {
    T* first = nullptr;
    T* last = nullptr;

    T* begin() const noexcept { return first; }
    T* end() const noexcept { return last; }
    std::size_t size() const noexcept { return static_cast<std::size_t>(last - first); }
    bool empty() const noexcept { return first == last; }

    friend bool operator==(const Range&, const Range&) = default;
};

// Splits a contiguous array into blocks of `block_size` elements (the last
// block may be shorter) and stores one Range per block.
//
// The array is divided into fixed slots of `block_size` elements. Every block
// starts at the beginning of its own slot and holds at most a slot's worth of
// items.
//
// Partitions: consecutive blocks are grouped into partitions whose items
// together fit in the slot of the partition's first block. A partition is
// the unit of parallel work (one index of a parallel loop). select() filters a partition and
// writes its kept items into the partition's first slot, so it merges the
// partition into one block in the same pass; afterwards the surviving blocks
// are regrouped into new partitions for the next call. Blocks therefore never
// need a separate compaction pass, and small blocks never mean small tasks.
//
// NUMA: the slots are split into one contiguous range per NUMA node, sized
// by each node's thread count. Partitions never cross a node boundary, so parallel_for() and select() process each node's blocks
// with that node's threads and never move items to another node. Work is
// stolen across nodes only once a node has none left (numa::Topology,
// thread_pool.hpp). With a single node none of this applies.
//
// Blocks does not own the data: the array must outlive it and must not be
// resized or reallocated while Blocks is in use. select() moves items around
// inside the array; elements outside the blocks are left in a valid but
// unspecified (moved-from) state.
// Use Blocks<const T> for read-only access.
template <typename T>
class SelectMoveBlocks;

template <typename T>
class Blocks {
    friend class SelectMoveBlocks<std::remove_const_t<T>>;

public:
    static constexpr std::size_t default_block_size = 8192;

    explicit Blocks(std::span<T> data, std::size_t block_size = default_block_size,
                    std::shared_ptr<const numa::Topology> topology = numa::Topology::system())
        : block_size_(block_size),
          data_begin_(data.data()),
          data_end_(data.data() + data.size()),
          topology_(std::move(topology)),
          item_count_(data.size()) {
        if (block_size == 0) {
            throw std::invalid_argument("pmt::Blocks: block_size must be greater than 0");
        }
        const std::size_t n = data.size();
        const std::size_t slots = (n + block_size - 1) / block_size;
        ranges_.reserve(slots);
        partitions_.reserve(slots + 1);
        for (std::size_t offset = 0; offset < n; offset += block_size) {
            T* first = data.data() + offset;
            partitions_.push_back(ranges_.size());  // one block per partition
            ranges_.push_back({first, first + std::min(block_size, n - offset)});
        }
        partitions_.push_back(ranges_.size());
        split_slots_by_node();
        node_partitions_ = node_slots_;  // block i is in slot i and partition i
    }

    // Number of blocks.
    std::size_t size() const noexcept { return ranges_.size(); }
    bool empty() const noexcept { return ranges_.empty(); }
    const Range<T>& operator[](std::size_t i) const noexcept { return ranges_[i]; }
    auto begin() const noexcept { return ranges_.begin(); }
    auto end() const noexcept { return ranges_.end(); }

    std::size_t block_size() const noexcept { return block_size_; }

    // Number of partitions (parallel tasks).
    std::size_t partition_count() const noexcept { return partitions_.size() - 1; }

    // Partition p holds blocks [partition_begin(p), partition_begin(p + 1)).
    std::size_t partition_begin(std::size_t p) const noexcept { return partitions_[p]; }

    const numa::Topology& topology() const noexcept { return *topology_; }

    // The node (an index into topology()) that block i belongs to.
    std::size_t node_of_block(std::size_t i) const noexcept {
        const std::size_t slot = static_cast<std::size_t>(ranges_[i].first - data_begin_) / block_size_;
        return static_cast<std::size_t>(
            std::upper_bound(node_slots_.begin(), node_slots_.end(), slot) - node_slots_.begin() - 1);
    }

    // Total number of items in all blocks.
    std::size_t item_count() const noexcept { return item_count_; }

    // Calls f(item) for every item, in parallel.
    //
    // Each partition is one index of the topology's parallel_for, and work
    // stealing lets idle threads take partitions from busy ones. Items within
    // a partition are processed in order on one thread.
    //
    // Items are processed concurrently in no particular order, so f must be
    // safe to call from several threads at once (the same f object is shared).
    template <typename F>
    void parallel_for(F&& f) const {
        for_each_partition([&](std::size_t p) {
            for (std::size_t b = partitions_[p]; b != partitions_[p + 1]; ++b) {
                apply_to(ranges_[b], f);
            }
        });
    }

    // Calls f(block) for every block (a Range<T>), in parallel, scheduled as
    // parallel_for: for work that handles a block's items together (e.g.
    // several of them at once, to overlap their memory accesses).
    template <typename F>
    void parallel_for_blocks(F&& f) const {
        for_each_partition([&](std::size_t p) {
            for (std::size_t b = partitions_[p]; b != partitions_[p + 1]; ++b) {
                f(ranges_[b]);
            }
        });
    }

    // Keeps only the items for which pred(item) is true, in parallel.
    //
    // Each partition is one task: it filters its blocks in order and writes
    // the kept items into the slot of its first block, which they fit in by
    // construction. The write position never passes the read position, so
    // this works in place, and it stays within one slot of the reads, so the
    // written cache lines are still in cache. Item order is preserved.
    //
    // Then, on one thread, each partition's merged block is kept (if not
    // empty) and the blocks are regrouped into partitions (greedily, as many
    // neighbours as fit in one slot, never across nodes), ready to be merged
    // by the next call.
    //
    // pred is called concurrently from several threads.
    template <typename Pred>
        requires(!std::is_const_v<T>)
    void select(Pred&& pred) {
        for_each_partition([&](std::size_t p) {
            const std::size_t first_block = partitions_[p];
            T* out = ranges_[first_block].first;
            for (std::size_t b = first_block; b != partitions_[p + 1]; ++b) {
                out = select_into(ranges_[b].first, ranges_[b].last, out, pred);
            }
            ranges_[first_block].last = out;  // the partition is now this block
        });
        regroup();
    }

    // Like select, but on positions instead of items: calls pred(i) with the
    // position i (in the array) of every element of the blocks, and keeps
    // the positions for which it is true as the new items, in order. The
    // elements are never read, so they may be uninitialized: on a new Blocks,
    // this fills the array and filters it in one pass, where parallel_for
    // (item = its position) and then select would take two.
    //
    // pred is called concurrently from several threads.
    template <typename Pred>
        requires(std::is_integral_v<T> && !std::is_const_v<T>)
    void select_positions(Pred&& pred) {
        for_each_partition([&](std::size_t p) {
            const std::size_t first_block = partitions_[p];
            T* out = ranges_[first_block].first;
            for (std::size_t b = first_block; b != partitions_[p + 1]; ++b) {
                out = select_positions_into(ranges_[b].first, ranges_[b].last, out, pred);
            }
            ranges_[first_block].last = out;
        });
        regroup();
    }

private:
    // Calls f(p) for every partition p, one call per partition, with each
    // node's partitions run by that node's threads.
    template <typename F>
    void for_each_partition(F&& f) const {
        topology_->parallel_for(std::span<const std::size_t>(node_partitions_), f);
    }

    // Filters [first, last) in order, writing kept items from `out` on, and
    // returns the new output end. `out` must not be after `first`.
    template <typename F>
    PMT_NOINLINE static void apply_to(Range<T> block, F& f) {
        for (T& item : block) f(item);
    }

    template <typename Pred>
    PMT_NOINLINE static T* select_into(T* first, T* last, T* out, Pred& pred) {
        for (T* in = first; in != last; ++in) {
            const bool keep = static_cast<bool>(pred(std::as_const(*in)));
            if constexpr (std::is_trivially_copyable_v<T>) {
                // Branch-free: always copy, only advance when the item is
                // kept. Avoids branch mispredictions when the outcome is
                // unpredictable. Safe because out <= in: the position written
                // has already been read.
                *out = *in;
                if (keep) ++out;  // compiles to a conditional move
            } else if (keep) {
                if (out != in) *out = std::move(*in);
                ++out;
            }
        }
        return out;
    }

    // select_into for select_positions: the item kept for position i is i.
    template <typename Pred>
    PMT_NOINLINE T* select_positions_into(T* first, T* last, T* out, Pred& pred) const {
        for (T* in = first; in != last; ++in) {
            const auto i = static_cast<std::size_t>(in - data_begin_);
            const bool keep = static_cast<bool>(pred(i));
            *out = static_cast<T>(i);  // branch-free, as in select_into (out <= in)
            if (keep) ++out;
        }
        return out;
    }

    // After select(): every partition's items are in its first block. Keeps
    // those blocks (if not empty) and groups them into new partitions.
    void regroup() {
        new_ranges_.clear();
        new_partitions_.clear();
        item_count_ = 0;
        for (std::size_t node = 0; node < topology_->size(); ++node) {
            const std::size_t node_begin = new_partitions_.size();
            std::size_t items = 0;     // items in the current partition
            std::size_t capacity = 0;  // slot size of its first block; 0: none open
            for (std::size_t p = node_partitions_[node]; p != node_partitions_[node + 1]; ++p) {
                const Range<T> block = ranges_[partitions_[p]];
                if (block.empty()) continue;
                if (capacity == 0 || items + block.size() > capacity) {
                    new_partitions_.push_back(new_ranges_.size());
                    items = 0;
                    capacity = slot_capacity(block.first);
                }
                items += block.size();
                item_count_ += block.size();
                new_ranges_.push_back(block);
            }
            node_partitions_[node] = node_begin;
        }
        node_partitions_[topology_->size()] = new_partitions_.size();
        new_partitions_.push_back(new_ranges_.size());
        std::swap(ranges_, new_ranges_);
        std::swap(partitions_, new_partitions_);
    }

    // Splits the slots into one contiguous range per node, in proportion to
    // each node's thread count.
    void split_slots_by_node() {
        node_slots_ = topology_->split(ranges_.size());  // one block per slot so far
    }

    // Number of elements in the slot that starts at `first`.
    std::size_t slot_capacity(const T* first) const noexcept {
        return std::min(block_size_, static_cast<std::size_t>(data_end_ - first));
    }

    std::vector<Range<T>> ranges_;
    std::vector<std::size_t> partitions_;  // partition p: blocks [partitions_[p], partitions_[p + 1])
    std::size_t block_size_;
    const T* data_begin_;
    const T* data_end_;
    std::shared_ptr<const numa::Topology> topology_;
    std::size_t item_count_;
    std::vector<std::size_t> node_slots_;       // node i: slots [node_slots_[i], node_slots_[i + 1])
    std::vector<std::size_t> node_partitions_;  // node i: partitions [node_partitions_[i], ...[i + 1])
    std::vector<Range<T>> new_ranges_;          // regroup()'s output, kept to reuse its memory
    std::vector<std::size_t> new_partitions_;
};

// Lets Blocks deduce T from a container: Blocks blocks(vec) gives Blocks<float>
// for a std::vector<float>, and Blocks<const float> for a const one.
template <std::ranges::contiguous_range R>
Blocks(R&&, std::size_t = 0)
    -> Blocks<std::remove_reference_t<std::ranges::range_reference_t<R>>>;

}  // namespace pmt
