#include "pmt/parallel/blocks.hpp"
#include "pmt/parallel/numa.hpp"

#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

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

// Blocks must cover the whole array in order, with no gaps or overlaps.
template <typename T>
void check_layout(const pmt::Blocks<T>& blocks, T* data, std::size_t n,
                  std::size_t block_size) {
    CHECK(blocks.size() == (n + block_size - 1) / block_size);
    T* expected_first = data;
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        CHECK(blocks[i].first == expected_first);
        CHECK(!blocks[i].empty());
        CHECK(blocks[i].size() <= block_size);
        if (i + 1 < blocks.size()) CHECK(blocks[i].size() == block_size);
        expected_first = blocks[i].last;
    }
    CHECK(expected_first == data + n);
}

void test_layout() {
    std::vector<int> v(3 * 8192 + 5);
    pmt::Blocks<int> blocks(v);
    check_layout(blocks, v.data(), v.size(), 8192);
    CHECK(blocks.size() == 4);
    CHECK(blocks[3].size() == 5);

    std::vector<int> exact(4 * 100);  // exact multiple: no empty tail block
    pmt::Blocks<int> exact_blocks(exact, 100);
    check_layout(exact_blocks, exact.data(), exact.size(), 100);
    CHECK(exact_blocks.size() == 4);

    std::vector<int> small(3);  // smaller than one block
    pmt::Blocks<int> small_blocks(small);
    CHECK(small_blocks.size() == 1);
    CHECK(small_blocks[0].size() == 3);
}

void test_empty() {
    std::vector<int> v;
    pmt::Blocks<int> blocks(v);
    CHECK(blocks.empty());
    std::atomic<int> calls{0};
    blocks.parallel_for([&](int&) { ++calls; });
    CHECK(calls == 0);
}

void test_zero_block_size_throws() {
    std::vector<int> v(10);
    bool threw = false;
    try {
        pmt::Blocks<int> blocks(v, 0);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    CHECK(threw);
}

// Every item is visited exactly once, including the short last block.
void test_parallel_for() {
    std::vector<int> v(123'456, 0);
    pmt::Blocks<int> blocks(v, 1000);

    std::atomic<std::size_t> calls{0};
    blocks.parallel_for([&](int& x) {
        ++x;
        ++calls;
    });

    CHECK(calls == v.size());
    for (int x : v) CHECK(x == 1);
}

// Works with the default block size and an array that is not a multiple of it.
void test_parallel_for_default_block_size() {
    std::vector<std::size_t> v(10 * 8192 + 17);
    std::iota(v.begin(), v.end(), std::size_t{0});
    pmt::Blocks blocks(v);

    blocks.parallel_for([](std::size_t& x) { x *= 2; });

    for (std::size_t i = 0; i < v.size(); ++i) CHECK(v[i] == 2 * i);
}

void test_const_and_deduction() {
    std::vector<long> v(20'000);
    std::iota(v.begin(), v.end(), 0L);
    const std::vector<long>& cv = v;

    pmt::Blocks blocks(cv);  // deduces Blocks<const long>
    static_assert(std::is_same_v<decltype(blocks), pmt::Blocks<const long>>);

    std::atomic<long> sum{0};
    blocks.parallel_for([&](const long& x) { sum += x; });
    const long n = static_cast<long>(v.size());
    CHECK(sum == n * (n - 1) / 2);
}

// Deterministic hash, so a "random" keep/drop decision is reproducible.
// SplitMix64's step: the seed plus the golden-ratio increment, then its
// finalizer (G. L. Steele, D. Lea and C. H. Flood, OOPSLA 2014; S. Vigna's
// public-domain splitmix64.c).
std::uint64_t mix(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Keeps each value with 50% chance; a different coin flip every round.
bool keep_half(std::uint64_t value, std::uint64_t round) {
    return (mix(value ^ mix(round)) & 1) != 0;
}

// All items, block by block, in order.
template <typename T>
std::vector<std::remove_const_t<T>> items(const pmt::Blocks<T>& blocks) {
    std::vector<std::remove_const_t<T>> out;
    for (const pmt::Range<T>& block : blocks) out.insert(out.end(), block.begin(), block.end());
    return out;
}

// Every block is non-empty, starts at the beginning of its own slot and
// fits in it, in increasing order.
template <typename T>
void check_slots(const pmt::Blocks<T>& blocks, const T* data, std::size_t n) {
    const std::size_t bs = blocks.block_size();
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        const std::size_t offset = static_cast<std::size_t>(blocks[i].first - data);
        CHECK(!blocks[i].empty());
        CHECK(offset % bs == 0);
        CHECK(blocks[i].size() <= std::min(bs, n - offset));
        if (i > 0) CHECK(blocks[i - 1].first < blocks[i].first);
    }
}

// Partitions cover the blocks in order, stay within one node, fit in the
// slot of their first block, and are grouped greedily: the next partition's
// first block would not have fit.
template <typename T>
void check_partitions(const pmt::Blocks<T>& blocks, const T* data, std::size_t n) {
    const std::size_t count = blocks.partition_count();
    CHECK(blocks.partition_begin(0) == 0);
    CHECK(blocks.partition_begin(count) == blocks.size());
    auto capacity = [&](std::size_t b) {
        const std::size_t offset = static_cast<std::size_t>(blocks[b].first - data);
        return std::min(blocks.block_size(), n - offset);
    };
    for (std::size_t p = 0; p < count; ++p) {
        const std::size_t first = blocks.partition_begin(p);
        const std::size_t last = blocks.partition_begin(p + 1);
        CHECK(first < last);
        std::size_t items = 0;
        for (std::size_t b = first; b < last; ++b) {
            CHECK(blocks.node_of_block(b) == blocks.node_of_block(first));
            items += blocks[b].size();
        }
        CHECK(items <= capacity(first));
        if (p + 1 < count && blocks.node_of_block(last) == blocks.node_of_block(first)) {
            CHECK(items + blocks[last].size() > capacity(first));
        }
    }
}

// Every item is still on the node of the slot it started in. Items are their
// original index, so their original slot is item / block_size.
void check_items_on_their_node(const pmt::Blocks<std::uint64_t>& blocks,
                               const std::vector<std::size_t>& node_of_slot) {
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        for (std::uint64_t item : blocks[i]) {
            CHECK(node_of_slot[item / blocks.block_size()] == blocks.node_of_block(i));
        }
    }
}

// Filters an array over and over, each element surviving each round with
// 50% chance, and compares against std::erase_if on a plain vector.
void test_iterative_select(std::size_t n, std::size_t block_size,
                           std::shared_ptr<const pmt::numa::Topology> topology =
                               pmt::numa::Topology::system()) {
    std::vector<std::uint64_t> data(n);
    std::iota(data.begin(), data.end(), std::uint64_t{0});
    std::vector<std::uint64_t> expected = data;
    pmt::Blocks<std::uint64_t> blocks(data, block_size, topology);
    check_partitions(blocks, data.data(), n);

    // Node of each slot, from the initial one-block-per-slot layout.
    std::vector<std::size_t> node_of_slot(blocks.size());
    for (std::size_t i = 0; i < blocks.size(); ++i) node_of_slot[i] = blocks.node_of_block(i);

    for (std::uint64_t round = 0; !expected.empty(); ++round) {
        auto keep = [round](std::uint64_t x) { return keep_half(x, round); };
        const std::size_t partitions_before = blocks.partition_count();
        blocks.select(keep);
        std::erase_if(expected, [&](std::uint64_t x) { return !keep(x); });

        CHECK(items(blocks) == expected);
        CHECK(blocks.item_count() == expected.size());
        check_slots(blocks, data.data(), n);
        check_items_on_their_node(blocks, node_of_slot);
        check_partitions(blocks, data.data(), n);
        // Every old partition was merged into at most one block.
        CHECK(blocks.size() <= partitions_before);
        // Greedy grouping: two neighbouring partitions on a node hold more
        // than a slot, so partitions stay proportional to the item count.
        CHECK(blocks.partition_count() <=
              2 * ((expected.size() + block_size - 1) / block_size) + 2 * topology->size());

        std::atomic<std::size_t> visited{0};
        blocks.parallel_for([&](std::uint64_t&) { ++visited; });
        CHECK(visited == expected.size());
    }
    CHECK(blocks.empty());
    CHECK(blocks.partition_count() == 0);
}

// select_positions on a new Blocks: the same items as filling every element
// with its position and then select, whatever the array held before (it is
// never read); afterwards select works as usual.
void test_select_positions(std::size_t n, std::size_t block_size,
                           std::shared_ptr<const pmt::numa::Topology> topology =
                               pmt::numa::Topology::system()) {
    std::vector<std::uint64_t> data(n, 0xDEADBEEFull);  // garbage: must not matter
    pmt::Blocks<std::uint64_t> blocks(data, block_size, topology);
    std::vector<std::size_t> node_of_slot(blocks.size());
    for (std::size_t i = 0; i < blocks.size(); ++i) node_of_slot[i] = blocks.node_of_block(i);

    std::atomic<std::size_t> calls{0};
    auto keep_first = [](std::uint64_t x) { return keep_half(x, 7); };
    blocks.select_positions([&](std::size_t i) {
        ++calls;
        return keep_first(i);
    });
    std::vector<std::uint64_t> expected(n);
    std::iota(expected.begin(), expected.end(), std::uint64_t{0});
    std::erase_if(expected, [&](std::uint64_t x) { return !keep_first(x); });
    CHECK(calls == n);
    CHECK(items(blocks) == expected);
    CHECK(blocks.item_count() == expected.size());
    check_slots(blocks, data.data(), n);
    check_items_on_their_node(blocks, node_of_slot);
    check_partitions(blocks, data.data(), n);

    for (std::uint64_t round = 0; !expected.empty(); ++round) {
        auto keep = [round](std::uint64_t x) { return keep_half(x, round); };
        blocks.select(keep);
        std::erase_if(expected, [&](std::uint64_t x) { return !keep(x); });
        CHECK(items(blocks) == expected);
        check_items_on_their_node(blocks, node_of_slot);
        check_partitions(blocks, data.data(), n);
    }
    CHECK(blocks.empty());
}

// select must keep order and move (not copy) non-trivial types.
void test_select_strings() {
    std::vector<std::string> data;
    for (int i = 0; i < 5000; ++i) data.push_back("item-" + std::to_string(i));
    std::vector<std::string> expected = data;
    pmt::Blocks<std::string> blocks(data, 64);

    for (std::uint64_t round = 0; round < 6; ++round) {
        auto keep = [round](const std::string& s) {
            return keep_half(std::hash<std::string>{}(s), round);
        };
        blocks.select(keep);
        std::erase_if(expected, [&](const std::string& s) { return !keep(s); });
        CHECK(items(blocks) == expected);
    }
}

// select() merges each partition into its first block, and regroups the
// blocks into partitions that fit in one slot.
void test_select_merges_partitions() {
    std::vector<int> data(10 * 100);
    std::iota(data.begin(), data.end(), 0);
    pmt::Blocks<int> blocks(data, 100);
    CHECK(blocks.partition_count() == 10);

    auto check = [&](std::vector<std::size_t> sizes, std::vector<std::size_t> starts,
                     std::vector<std::size_t> partition_begins) {
        CHECK(blocks.size() == sizes.size());
        for (std::size_t i = 0; i < sizes.size(); ++i) {
            CHECK(blocks[i].size() == sizes[i]);
            CHECK(static_cast<std::size_t>(blocks[i].first - data.data()) == starts[i] * 100);
        }
        CHECK(blocks.partition_count() + 1 == partition_begins.size());
        for (std::size_t p = 0; p < partition_begins.size(); ++p) {
            CHECK(blocks.partition_begin(p) == partition_begins[p]);
        }
        check_partitions(blocks, data.data(), data.size());
    };

    // Keep the first 30 of every 100: ten blocks of 30, which group 3, 3, 3, 1.
    blocks.select([](int x) { return x % 100 < 30; });
    check({30, 30, 30, 30, 30, 30, 30, 30, 30, 30}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}, {0, 3, 6, 9, 10});

    // Keep everything: each partition is merged into its first slot.
    std::vector<int> expected = items(blocks);
    blocks.select([](int) { return true; });
    check({90, 90, 90, 30}, {0, 3, 6, 9}, {0, 1, 2, 3, 4});
    CHECK(items(blocks) == expected);

    // Keep the first 10 of every 100: 30 + 30 + 30 + 10 fits in one slot.
    blocks.select([](int x) { return x % 100 < 10; });
    check({30, 30, 30, 10}, {0, 3, 6, 9}, {0, 4});

    std::erase_if(expected, [](int x) { return x % 100 >= 10; });
    blocks.select([](int) { return true; });
    check({100}, {0}, {0, 1});
    CHECK(items(blocks) == expected);

    // Keep nothing: no blocks or partitions left.
    blocks.select([](int) { return false; });
    CHECK(blocks.empty());
    CHECK(blocks.partition_count() == 0);
    blocks.select([](int) { return true; });  // still fine when empty
    CHECK(blocks.empty());
}

// Virtual nodes: slots are split into contiguous, near-equal ranges per node,
// and every item is processed once.
void test_numa_virtual_nodes() {
    const auto topology = pmt::numa::Topology::virtual_nodes(3);
    CHECK(topology->size() == 3);

    std::vector<int> v(100 * 64);
    pmt::Blocks<int> blocks(v, 64, topology);

    std::vector<std::size_t> per_node(3, 0);
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        if (i > 0) CHECK(blocks.node_of_block(i - 1) <= blocks.node_of_block(i));
        ++per_node[blocks.node_of_block(i)];
    }
    for (std::size_t count : per_node) CHECK(count == 33 || count == 34);

    std::vector<std::atomic<int>> visits(v.size());
    blocks.parallel_for([&](int& x) { ++visits[static_cast<std::size_t>(&x - v.data())]; });
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        for (const int& x : blocks[i]) CHECK(visits[static_cast<std::size_t>(&x - v.data())] == 1);
    }

    // A node with no slots (more nodes than slots) is fine.
    std::vector<int> tiny(2 * 64, 1);
    pmt::Blocks<int> tiny_blocks(tiny, 64, topology);
    std::atomic<int> sum{0};
    tiny_blocks.parallel_for([&](int& x) { sum += x; });
    CHECK(sum == 128);
}

// An exception thrown in a loop on several nodes reaches the caller after all
// indices finish.
void test_numa_exception() {
    const auto topology = pmt::numa::Topology::virtual_nodes(3);
    bool caught = false;
    try {
        topology->parallel_for(std::size_t{30}, [](std::size_t j) {
            if (j == 17) throw std::runtime_error("index 17");
        });
    } catch (const std::runtime_error&) {
        caught = true;
    }
    CHECK(caught);
}

}  // namespace

int main() {
    test_layout();
    test_empty();
    test_zero_block_size_throws();
    test_parallel_for();
    test_parallel_for_default_block_size();
    test_const_and_deduction();
    test_select_merges_partitions();
    test_select_strings();
    test_iterative_select(1'000'000, pmt::Blocks<int>::default_block_size);
    test_iterative_select(100'000, 64);
    test_iterative_select(100'000, 1);
    test_iterative_select(1, 8);
    test_select_positions(1'000'000, pmt::Blocks<int>::default_block_size);
    test_select_positions(100'000, 64);
    test_select_positions(100'000, 1);
    test_select_positions(1, 8);
    test_select_positions(0, 8);
    test_numa_virtual_nodes();
    test_numa_exception();
    for (std::size_t nodes : {2, 3, 5}) {
        const auto topology = pmt::numa::Topology::virtual_nodes(nodes);
        test_iterative_select(100'000, 64, topology);
        test_iterative_select(1'000'000, pmt::Blocks<int>::default_block_size, topology);
        test_select_positions(100'000, 64, topology);
        test_select_positions(1'000'000, pmt::Blocks<int>::default_block_size, topology);
    }
    std::puts("All tests passed");
    return 0;
}
