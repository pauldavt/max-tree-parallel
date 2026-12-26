// Iterative filtering benchmark: every round filters the items, then runs one
// parallel pass over the survivors, until no items are left.
//
// Compares pmt::Blocks::select (in place, merging partitions as it filters)
// against the usual ways to filter an array:
//   - std::erase_if on a std::vector (sequential, in place)
//   - a parallel filter on the thread pool: count per chunk, prefix sum,
//     copy the kept items into a second array, swap (out of place)
//
// Workloads (how even the work is):
//   uniform        every item survives a round with 50% chance; cheap work
//   heavy-random   as uniform, but 1 in 16 items, scattered at random, costs
//                  64 extra hash rounds in both the filter and the pass
//   heavy-cluster  as heavy-random, but the heavy items are the first 1/16
//                  of the array, all together
//   uneven-filter  the first quarter of the array survives with 80% chance
//                  per round, the rest with 30%; cheap work
//
// Usage: select_bench [log2(items) = 26] [repetitions = 3] [workload = all]
// With one workload, a per-round table is printed as well.

#include "pmt/parallel/blocks.hpp"
#include "pmt/parallel/numa.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <numeric>
#include <string>
#include <vector>

namespace {

// f(i) for every i in [0, n), in parallel on the thread pool, in chunks.
template <typename F>
void parallel_items(std::size_t n, F&& f) {
    constexpr std::size_t chunk = 8192;
    pmt::numa::Topology::system()->parallel_for((n + chunk - 1) / chunk, [&](std::size_t c) {
        const std::size_t end = std::min(n, (c + 1) * chunk);
        for (std::size_t i = c * chunk; i != end; ++i) f(i);
    });
}

// An item holds its original index (its id) in the upper bits and a counter
// that the per-round work increments in the lower bits, so the workloads can
// tell items apart wherever filtering has moved them.
using Item = std::uint64_t;
constexpr int id_shift = 24;
std::uint64_t id_of(Item x) { return x >> id_shift; }

using Clock = std::chrono::steady_clock;

// Number of items at the start; set in main().
std::size_t g_items = 0;

// SplitMix64's step: the seed plus the golden-ratio increment, then its
// finalizer (G. L. Steele, D. Lea and C. H. Flood, OOPSLA 2014; S. Vigna's
// public-domain splitmix64.c).
std::uint64_t mix(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Extra work: `rounds` more rounds of hashing.
std::uint64_t burn(std::uint64_t h, int rounds) {
    for (int i = 0; i < rounds; ++i) h = mix(h);
    return h;
}

// Workloads: cost(id) is the extra hash rounds an item takes in the filter
// and in the pass, keep_percent(id) its chance to survive a round.
constexpr int heavy_rounds = 64;

struct Uniform {
    static constexpr const char* name = "uniform";
    static int cost(std::uint64_t) { return 0; }
    static unsigned keep_percent(std::uint64_t) { return 50; }
};

struct HeavyRandom {
    static constexpr const char* name = "heavy-random";
    static int cost(std::uint64_t id) { return (mix(id) & 15) == 0 ? heavy_rounds : 0; }
    static unsigned keep_percent(std::uint64_t) { return 50; }
};

struct HeavyCluster {
    static constexpr const char* name = "heavy-cluster";
    static int cost(std::uint64_t id) { return id < g_items / 16 ? heavy_rounds : 0; }
    static unsigned keep_percent(std::uint64_t) { return 50; }
};

struct UnevenFilter {
    static constexpr const char* name = "uneven-filter";
    static int cost(std::uint64_t) { return 0; }
    static unsigned keep_percent(std::uint64_t id) { return id < g_items / 4 ? 80 : 30; }
};

// The filter: a different, deterministic coin flip for every item and round.
template <typename W>
struct Keep {
    std::uint64_t seed;
    bool operator()(Item x) const {
        const std::uint64_t id = id_of(x);
        const std::uint64_t h = burn(mix(id ^ seed), W::cost(id));
        return h % 100 < W::keep_percent(id);
    }
};

// The per-round work on the survivors.
template <typename W>
void work(Item& x) {
    const std::uint64_t id = id_of(x);
    const int cost = W::cost(id);
    x += cost == 0 ? 1 : 1 + (burn(id, cost) & 1);
}

// Order-sensitive checksum, to check all approaches agree.
struct Checksum {
    std::uint64_t h = 0;
    void add(Item x) { h = mix(h ^ x); }
};

struct RoundStats {
    std::size_t items = 0;   // items left after the filter
    std::size_t blocks = 0;  // blocks after the filter (Blocks only)
    double filter_ms = 0;
    double process_ms = 0;
    std::uint64_t checksum = 0;
};

double ms_since(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

// Interface every approach implements: filter(keep), process(), checksum().
template <typename Impl, typename W>
std::vector<RoundStats> run(std::size_t n) {
    Impl impl(n);
    std::vector<RoundStats> rounds;
    for (std::uint64_t round = 0; impl.item_count() > 0; ++round) {
        RoundStats s;
        const Keep<W> keep{mix(round)};

        auto t0 = Clock::now();
        impl.filter(keep);
        s.filter_ms = ms_since(t0);

        t0 = Clock::now();
        impl.process();
        s.process_ms = ms_since(t0);

        s.items = impl.item_count();
        s.blocks = impl.block_count();
        s.checksum = impl.checksum();
        rounds.push_back(s);
    }
    return rounds;
}

std::vector<Item> make_data(std::size_t n) {
    std::vector<Item> v(n);
    for (std::size_t i = 0; i < n; ++i) v[i] = Item{i} << id_shift;
    return v;
}

std::uint64_t checksum_vector(const std::vector<Item>& v) {
    Checksum c;
    for (Item x : v) c.add(x);
    return c.h;
}

template <typename W>
struct EraseIf {
    std::vector<Item> v;
    explicit EraseIf(std::size_t n) : v(make_data(n)) {}
    void filter(Keep<W> keep) {
        std::erase_if(v, [&](Item x) { return !keep(x); });
    }
    void process() {
        parallel_items(v.size(), [&](std::size_t i) { work<W>(v[i]); });
    }
    std::size_t item_count() const { return v.size(); }
    std::size_t block_count() const { return 0; }
    std::uint64_t checksum() const { return checksum_vector(v); }
};

template <typename W>
struct ParallelCopy {
    static constexpr std::size_t chunk = 8192;
    std::vector<Item> a, b;  // two buffers of n items; src holds the items
    Item* src;
    Item* dst;
    std::size_t size;
    std::vector<std::size_t> offsets;
    explicit ParallelCopy(std::size_t n) : a(make_data(n)), b(n), src(a.data()), dst(b.data()), size(n) {}

    void filter(Keep<W> keep) {
        const std::size_t n = size;
        const std::size_t chunks = (n + chunk - 1) / chunk;
        offsets.assign(chunks + 1, 0);
        // 1. Count kept items per chunk.
        pmt::numa::Topology::system()->parallel_for(chunks, [&](std::size_t c) {
            std::size_t count = 0;
            const std::size_t end = std::min(n, (c + 1) * chunk);
            for (std::size_t i = c * chunk; i != end; ++i) count += keep(src[i]);
            offsets[c + 1] = count;
        });
        // 2. Prefix sum: where each chunk's output starts.
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        // 3. Copy kept items to their place in the other buffer.
        pmt::numa::Topology::system()->parallel_for(chunks, [&](std::size_t c) {
            // Branch-free, but dropped items go to a local so no write lands
            // in the next chunk's output.
            Item* o = dst + offsets[c];
            Item discard;
            const std::size_t end = std::min(n, (c + 1) * chunk);
            for (std::size_t i = c * chunk; i != end; ++i) {
                const bool k = keep(src[i]);
                *(k ? o : &discard) = src[i];
                o += k;
            }
        });
        std::swap(src, dst);
        size = offsets[chunks];
    }
    void process() {
        parallel_items(size, [&](std::size_t i) { work<W>(src[i]); });
    }
    std::size_t item_count() const { return size; }
    std::size_t block_count() const { return 0; }
    std::uint64_t checksum() const {
        Checksum c;
        for (std::size_t i = 0; i < size; ++i) c.add(src[i]);
        return c.h;
    }
};

template <typename W>
struct BlocksSelect {
    std::vector<Item> data;
    pmt::Blocks<Item> blocks;
    explicit BlocksSelect(std::size_t n)
        : data(make_data(n)), blocks(data, pmt::Blocks<Item>::default_block_size) {}
    void filter(Keep<W> keep) { blocks.select(keep); }
    void process() { blocks.parallel_for([](Item& x) { work<W>(x); }); }
    std::size_t item_count() const { return blocks.item_count(); }
    std::size_t block_count() const { return blocks.size(); }
    std::uint64_t checksum() const {
        Checksum c;
        for (const auto& block : blocks)
            for (Item x : block) c.add(x);
        return c.h;
    }
};

struct Approach {
    std::string name;
    std::function<std::vector<RoundStats>(std::size_t)> run;
};

// Runs every approach on workload W and prints the results. Returns false if
// the approaches disagree.
template <typename W>
bool benchmark(std::size_t n, int reps, bool per_round) {
    const std::vector<Approach> approaches = {
        {"std::erase_if", run<EraseIf<W>, W>},
        {"parallel copy", run<ParallelCopy<W>, W>},
        {"Blocks::select", run<BlocksSelect<W>, W>},
    };

    // Best run (lowest total time) per approach.
    std::vector<std::vector<RoundStats>> best(approaches.size());
    for (std::size_t a = 0; a < approaches.size(); ++a) {
        double best_total = 1e300;
        for (int r = 0; r < reps; ++r) {
            auto rounds = approaches[a].run(n);
            double total = 0;
            for (const auto& s : rounds) total += s.filter_ms + s.process_ms;
            if (total < best_total) {
                best_total = total;
                best[a] = std::move(rounds);
            }
        }
    }

    std::printf("== %s (%zu rounds)\n", W::name, best[0].size());

    // All approaches must produce the same items in the same order.
    for (std::size_t a = 1; a < approaches.size(); ++a) {
        bool same = best[a].size() == best[0].size();
        for (std::size_t r = 0; same && r < best[0].size(); ++r) {
            same = best[a][r].items == best[0][r].items &&
                   best[a][r].checksum == best[0][r].checksum;
        }
        if (!same) {
            std::printf("MISMATCH: %s differs from %s\n", approaches[a].name.c_str(),
                        approaches[0].name.c_str());
            return false;
        }
    }

    if (per_round) {
        // Per round: filter + process time in ms (block count for Blocks).
        std::printf("Per round, filter + process (ms) [blocks]\n%5s %10s", "round", "items");
        for (const auto& a : approaches) std::printf(" %22s", a.name.c_str());
        std::printf("\n");
        for (std::size_t r = 0; r < best[0].size(); ++r) {
            std::printf("%5zu %10zu", r, best[0][r].items);
            for (std::size_t a = 0; a < approaches.size(); ++a) {
                const auto& s = best[a][r];
                char cell[64];
                if (approaches[a].name.find("Blocks") != std::string::npos) {
                    std::snprintf(cell, sizeof cell, "%.2f [%zu]", s.filter_ms + s.process_ms, s.blocks);
                } else {
                    std::snprintf(cell, sizeof cell, "%.2f", s.filter_ms + s.process_ms);
                }
                std::printf(" %22s", cell);
            }
            std::printf("\n");
        }
        std::printf("\n");
    }

    std::printf("%-22s %10s %10s %10s %10s\n", "approach", "filter ms", "process ms", "total ms",
                "speedup");
    double base = 0;
    for (const auto& s : best[0]) base += s.filter_ms + s.process_ms;
    for (std::size_t a = 0; a < approaches.size(); ++a) {
        double f = 0, p = 0;
        for (const auto& s : best[a]) {
            f += s.filter_ms;
            p += s.process_ms;
        }
        std::printf("%-22s %10.1f %10.1f %10.1f %9.2fx\n", approaches[a].name.c_str(), f, p,
                    f + p, base / (f + p));
    }
    std::printf("\n");
    return true;
}

struct Workload {
    const char* name;
    bool (*benchmark)(std::size_t n, int reps, bool per_round);
};

}  // namespace

int main(int argc, char** argv) {
    const int log2_n = argc > 1 ? std::atoi(argv[1]) : 26;
    const int reps = argc > 2 ? std::atoi(argv[2]) : 3;
    const std::string which = argc > 3 ? argv[3] : "all";
    const std::size_t n = std::size_t{1} << log2_n;
    g_items = n;

    const Workload workloads[] = {
        {Uniform::name, benchmark<Uniform>},
        {HeavyRandom::name, benchmark<HeavyRandom>},
        {HeavyCluster::name, benchmark<HeavyCluster>},
        {UnevenFilter::name, benchmark<UnevenFilter>},
    };

    std::printf("%zu items (%.0f MiB), %d threads, %zu NUMA node(s), best of %d runs\n\n", n,
                static_cast<double>(n * sizeof(Item)) / (1 << 20),
                pmt::numa::Topology::system()->concurrency(), pmt::numa::Topology::system()->size(),
                reps);

    bool found = false;
    for (const Workload& w : workloads) {
        if (which != "all" && which != w.name) continue;
        found = true;
        if (!w.benchmark(n, reps, which != "all")) return 1;
    }
    if (!found) {
        std::printf("unknown workload '%s'; use all", which.c_str());
        for (const Workload& w : workloads) std::printf(", %s", w.name);
        std::printf("\n");
        return 1;
    }
    return 0;
}
