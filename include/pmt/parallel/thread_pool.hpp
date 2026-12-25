#pragma once

// pmt::ThreadPool: the thread pool. It runs every numa::Topology loop
// (numa.hpp).
//
// - On Linux, threads are pinned to the CPUs the process may use (its
//   affinity mask, e.g. from numactl or taskset), at most one thread per CPU.
//   The topology comes from /sys: NUMA nodes, L3 caches and cores (hardware
//   threads of one core with SMT). Elsewhere: one thread per hardware
//   thread, not pinned, one node, no cache or core levels.
// - The active threads (active_threads(), all by default) are spread over the
//   CPUs: the same number per node as far as possible, within a node over the
//   L3 caches, one hardware thread per core before a second one.
//   set_active_threads re-pins the threads.
// - Active threads are numbered in topology order: a node's threads have
//   consecutive numbers, within it those of an L3 cache, within that those of
//   a core. The calling thread is thread 0, on thread 0's CPU during a loop;
//   the thread that created the pool stays there between loops (parallel();
//   set_keep_caller_pinned(false): only during loops, as for other callers).
// - for_split(split, f): node i's indices [split[i], split[i + 1]) are split
//   evenly over node i's threads (a split with another number of ranges:
//   range i over the i-th of that many equal groups of threads); then each thread runs its range and steals
//   half of another thread's remaining range: first from the other hardware
//   threads of its core, then from those sharing its L3 cache, then from its
//   node, and last (on by default; off with PMT_CROSS_NODE_STEALING=0) from
//   other nodes.
// - Idle threads wait on a generation counter: they spin briefly, then sleep
//   (a futex on Linux, std::atomic::wait elsewhere); a new loop wakes them
//   all with one call.
// - Loops are not nested: a loop started inside a loop, or while another
//   thread runs one, runs on the calling thread alone.
// For testing: PMT_FAKE_NUMA_NODES=k splits the CPUs into k nodes,
// PMT_FAKE_L3_SIZE=k a node into L3 groups of k CPUs, PMT_FAKE_SMT=k an L3
// group into cores of k hardware threads.

// PMT_POOL_LINUX: the Linux parts (pinning, /sys, futex); 0 compiles the
// portable pool on Linux too.
#ifndef PMT_POOL_LINUX
#if defined(__linux__)
#define PMT_POOL_LINUX 1
#else
#define PMT_POOL_LINUX 0
#endif
#endif

#if PMT_POOL_LINUX
#include <pthread.h>
#include <sched.h>
#include <linux/futex.h>
#include <sys/syscall.h>
#include <unistd.h>
#endif

#include <algorithm>
#include <atomic>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <new>
#include <span>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

namespace pmt {

// MSVC warns (C4324) that alignas pads ThreadData and the pool: it is meant to.
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4324)
#endif

class ThreadPool {
public:
    // The process's pool, on every CPU it may use (created on first use).
    static ThreadPool& instance() {
        static ThreadPool pool(allowed_cpus().size());
        return pool;
    }

    explicit ThreadPool(std::size_t max_threads) : cpus_(allowed_cpus()) {
        const std::size_t n_cpus = cpus_.size();
        os_nodes_ = numa_nodes(cpus_);
        if (const char* fake = env("PMT_FAKE_NUMA_NODES"); fake != nullptr && std::atoi(fake) > 0) {
            const std::size_t k = static_cast<std::size_t>(std::atoi(fake));
            for (std::size_t i = 0; i < n_cpus; ++i) os_nodes_[i] = static_cast<int>(i * k / n_cpus);
        }
        l3s_.resize(n_cpus);
        cores_.resize(n_cpus);
        for (std::size_t i = 0; i < n_cpus; ++i) {
            l3s_[i] = l3_id(cpus_[i]);
            cores_[i] = core_id(cpus_[i]);
            if (cores_[i] < 0) cores_[i] = cpus_[i];
        }
        // Topology order: node, L3 cache, core, CPU number.
        std::vector<std::tuple<int, long, long, int>> order;
        for (std::size_t i = 0; i < n_cpus; ++i) order.emplace_back(os_nodes_[i], l3s_[i], cores_[i], cpus_[i]);
        std::sort(order.begin(), order.end());
        for (std::size_t i = 0; i < n_cpus; ++i) std::tie(os_nodes_[i], l3s_[i], cores_[i], cpus_[i]) = order[i];
        if (const char* fake = env("PMT_FAKE_L3_SIZE"); fake != nullptr && std::atoi(fake) > 0) {
            const std::size_t k = static_cast<std::size_t>(std::atoi(fake));
            std::size_t begin = 0;
            for (std::size_t i = 0; i < n_cpus; ++i) {
                if (i > 0 && os_nodes_[i] != os_nodes_[i - 1]) begin = i;
                l3s_[i] = static_cast<long>(begin + (i - begin) / k * k);
            }
        }
        if (const char* fake = env("PMT_FAKE_SMT"); fake != nullptr && std::atoi(fake) > 0) {
            const std::size_t k = static_cast<std::size_t>(std::atoi(fake));
            std::size_t begin = 0;
            for (std::size_t i = 0; i < n_cpus; ++i) {
                if (i > 0 && (os_nodes_[i] != os_nodes_[i - 1] || l3s_[i] != l3s_[i - 1])) begin = i;
                cores_[i] = static_cast<long>(begin + (i - begin) / k * k);
            }
        }
        spread_ = spread_order();
        max_threads_ = std::max<std::size_t>(1, std::min(max_threads, n_cpus));
        active_ = max_threads_;
        const char* cross = env("PMT_CROSS_NODE_STEALING");
        cross_node_ = !(cross != nullptr && cross[0] == '0');
        threads_ = std::make_unique<ThreadData[]>(max_threads_);
        assign_cpus(active_);
        create_threads();
    }

    ~ThreadPool() {
        terminating_.store(true, std::memory_order_relaxed);
        generation_.fetch_add(1, std::memory_order_release);
        wake_all();
        for (std::size_t i = 1; i < max_threads_; ++i) threads_[i].thread.join();
        if (home_saved_ && std::this_thread::get_id() == home_) restore_self(home_affinity_);
    }

    ThreadPool(const ThreadPool&) = delete;
    ThreadPool& operator=(const ThreadPool&) = delete;

    std::size_t max_threads() const noexcept { return max_threads_; }
    std::size_t active_threads() const noexcept { return active_; }

    // The threads the loops use (0 or more than max_threads(): all); re-pins
    // them. Not during a loop.
    void set_active_threads(std::size_t n) {
        if (n == 0 || n > max_threads_) n = max_threads_;
        if (n == active_) return;
        active_ = n;
        assign_cpus(n);
    }

    // Whether the thread that created the pool stays pinned to thread 0's
    // CPU between loops (true, the default: no system calls per loop). False
    // pins it only during each loop, as any other caller, and restores its
    // affinity now if called from it: for hosts such as Python, whose main
    // thread must keep its CPUs (threads it starts later inherit them). Not
    // during a loop.
    void set_keep_caller_pinned(bool on) {
        keep_home_pinned_ = on;
        if (!on && home_saved_ && std::this_thread::get_id() == home_) {
            restore_self(home_affinity_);
            home_saved_ = false;
            home_cpu_ = -1;
        }
    }

    // The NUMA nodes of the active threads (numbered 0, 1, ...): their count,
    // operating-system ids and threads [node_begin(i), node_begin(i + 1)).
    std::size_t nodes() const noexcept { return node_begin_.size() - 1; }
    int node_id(std::size_t node) const noexcept { return node_ids_[node]; }
    std::size_t node_begin(std::size_t node) const noexcept { return node_begin_[node]; }

    // f(context, j) for every j in [split.front(), split.back()), in
    // parallel; range i's indices first go to group i's threads (see the top:
    // the nodes' threads for a split of nodes() + 1 entries, else equal
    // groups; more ranges than threads: all indices over all threads).
    // f must not throw.
    void for_split(std::span<const std::size_t> split, void (*f)(void*, std::size_t), void* context) {
        const std::size_t first = split.front(), count = split.back() - first;
        if (count == 0) return;
        if (count >= (std::size_t{1} << 32)) throw std::length_error("ThreadPool: too many indices");
        Busy busy(*this);
        if (count == 1 || active_ == 1 || !busy.owner) {
            for (std::size_t j = first; j < split.back(); ++j) f(context, j);
            return;
        }
        // The initial ranges: per group, its indices over its threads.
        const std::size_t ranges = split.size() - 1;
        const bool by_group = ranges <= active_;
        const std::size_t groups = by_group ? ranges : 1;
        for (std::size_t g = 0; g < groups; ++g) {
            const std::size_t tb = group_begin(g, groups), te = group_begin(g + 1, groups);
            const std::size_t b = by_group ? split[g] - first : 0, e = by_group ? split[g + 1] - first : count;
            const std::size_t threads = te - tb, n = e - b;
            std::size_t begin = b;
            for (std::size_t t = 0; t < threads; ++t) {
                const std::size_t end = begin + n / threads + (t < n % threads ? 1 : 0);
                threads_[tb + t].range.store(pack(begin, end), std::memory_order_relaxed);
                begin = end;
            }
        }
        struct Loop {
            ThreadPool* pool;
            void (*f)(void*, std::size_t);
            void* context;
            std::size_t first;
        } loop{this, f, context, first};
        parallel(
            [](void* data, std::size_t thread) {
                const Loop& l = *static_cast<const Loop*>(data);
                std::size_t j = 0;
                while (l.pool->find_work(thread, &j)) l.f(l.context, l.first + j);
            },
            &loop);
    }

private:
    static constexpr std::size_t kCacheLine = 64;
    static constexpr unsigned kSpinBeforeSleep = 1u << 14;
    enum : std::size_t { kCore = 0, kL3 = 1, kNode = 2, kLevels = 3 };

    struct alignas(kCacheLine) ThreadData {
        std::atomic<std::uint64_t> range{0};  // [begin, end) of its indices, packed
        ThreadPool* pool = nullptr;
        std::thread thread;  // none for thread 0 (the caller)
        std::size_t number = 0;
        int cpu = -1;
        std::size_t level_node = 0;  // its node, numbered 0, 1, ...
        // The threads of its core, L3 group and node: [level_begin, level_end).
        std::size_t level_begin[kLevels] = {}, level_end[kLevels] = {};
    };

    // Ownership of the pool for one loop: false if a loop is already running
    // (nested, or on another thread).
    struct Busy {
        ThreadPool& pool;
        bool owner;
        explicit Busy(ThreadPool& p) : pool(p), owner(!p.busy_.exchange(true, std::memory_order_acquire)) {}
        ~Busy() {
            if (owner) pool.busy_.store(false, std::memory_order_release);
        }
    };

    // The first thread of group g of `groups` (g == groups: the end): the
    // nodes' threads for groups == nodes(), else equal shares of the active
    // threads (more groups than threads: several groups share a thread).
    std::size_t group_begin(std::size_t g, std::size_t groups) const {
        if (groups == nodes()) return node_begin_[g];
        return g * active_ / groups;
    }

    static std::uint64_t pack(std::size_t begin, std::size_t end) {
        return static_cast<std::uint64_t>(static_cast<std::uint32_t>(begin)) |
               (static_cast<std::uint64_t>(static_cast<std::uint32_t>(end)) << 32);
    }
    static std::size_t begin_of(std::uint64_t r) { return static_cast<std::uint32_t>(r); }
    static std::size_t end_of(std::uint64_t r) { return static_cast<std::size_t>(r >> 32); }

    static std::vector<int> allowed_cpus() {
        std::vector<int> cpus;
#if PMT_POOL_LINUX
        cpu_set_t set;
        CPU_ZERO(&set);
        if (sched_getaffinity(0, sizeof set, &set) == 0)
            for (int c = 0; c < CPU_SETSIZE; ++c)
                if (CPU_ISSET(c, &set)) cpus.push_back(c);
#endif
        if (cpus.empty()) {
            const unsigned n = std::max(std::thread::hardware_concurrency(), 1u);
            for (unsigned c = 0; c < n; ++c) cpus.push_back(static_cast<int>(c));
        }
        return cpus;
    }

    // The node of each CPU, from /sys/devices/system/node/node*/cpulist (none: 0).
    static std::vector<int> numa_nodes(const std::vector<int>& cpus) {
#if !PMT_POOL_LINUX
        return std::vector<int>(cpus.size(), 0);
#else
        std::vector<int> node_of_cpu(CPU_SETSIZE, 0);
        for (int node = 0; node < 4096; ++node) {
            const std::string path = "/sys/devices/system/node/node" + std::to_string(node) + "/cpulist";
            std::FILE* f = std::fopen(path.c_str(), "r");
            if (f == nullptr) {
                if (node > 0) break;
                continue;
            }
            char line[4096];
            if (std::fgets(line, sizeof line, f) != nullptr) {
                char* p = line;  // a list like 0-3,8-11
                while (*p != '\0' && *p != '\n') {
                    char* end = nullptr;
                    const long lo = std::strtol(p, &end, 10);
                    if (end == p) break;
                    long hi = lo;
                    p = end;
                    if (*p == '-') {
                        hi = std::strtol(p + 1, &end, 10);
                        p = end;
                    }
                    for (long c = std::max(lo, 0L); c <= hi && c < CPU_SETSIZE; ++c)
                        node_of_cpu[static_cast<std::size_t>(c)] = node;
                    if (*p == ',') ++p;
                }
            }
            std::fclose(f);
        }
        std::vector<int> nodes;
        for (int c : cpus) nodes.push_back(node_of_cpu[static_cast<std::size_t>(c)]);
        return nodes;
#endif
    }

    // An environment variable, or nullptr (MSVC calls std::getenv unsafe,
    // C4996: the pool reads each one once, at its start).
    static const char* env(const char* name) {
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#endif
        return std::getenv(name);
#if defined(_MSC_VER)
#pragma warning(pop)
#endif
    }

#if PMT_POOL_LINUX
    static long read_first(const std::string& path) {
        std::FILE* f = std::fopen(path.c_str(), "r");
        if (f == nullptr) return -1;
        long first = -1;
        if (std::fscanf(f, "%ld", &first) != 1) first = -1;
        std::fclose(f);
        return first;
    }
#endif

    // The L3 cache of cpu: the smallest CPU sharing it (-1: unknown).
    static long l3_id([[maybe_unused]] int cpu) {
#if !PMT_POOL_LINUX
        return -1;
#else
        const std::string dir = "/sys/devices/system/cpu/cpu" + std::to_string(cpu) + "/cache/index";
        for (int index = 0; index < 16; ++index) {
            if (read_first(dir + std::to_string(index) + "/level") != 3) continue;
            return read_first(dir + std::to_string(index) + "/shared_cpu_list");
        }
        return -1;
#endif
    }

    // The core of cpu: the smallest of its hardware threads (-1: unknown).
    static long core_id([[maybe_unused]] int cpu) {
#if !PMT_POOL_LINUX
        return -1;
#else
        return read_first("/sys/devices/system/cpu/cpu" + std::to_string(cpu) + "/topology/thread_siblings_list");
#endif
    }

    // Sleeps while generation_ is `seen` (it may wake early); wakes all.
    void wait_generation(std::uint32_t seen) {
#if PMT_POOL_LINUX
        syscall(SYS_futex, reinterpret_cast<std::uint32_t*>(&generation_), FUTEX_WAIT_PRIVATE, seen, nullptr,
                nullptr, 0);
#else
        generation_.wait(seen, std::memory_order_acquire);
#endif
    }
    void wake_generation() {
#if PMT_POOL_LINUX
        syscall(SYS_futex, reinterpret_cast<std::uint32_t*>(&generation_), FUTEX_WAKE_PRIVATE, INT_MAX, nullptr,
                nullptr, 0);
#else
        generation_.notify_all();
#endif
    }

    // A thread's CPU affinity (Linux; elsewhere nothing to save).
#if PMT_POOL_LINUX
    using Affinity = cpu_set_t;
    static bool pin(pthread_t thread, int cpu) {
        cpu_set_t set;
        CPU_ZERO(&set);
        CPU_SET(cpu, &set);
        return pthread_setaffinity_np(thread, sizeof set, &set) == 0;
    }
#else
    struct Affinity {};
#endif

    static void cpu_relax() {
#if defined(__x86_64__) || defined(__i386__)
        __builtin_ia32_pause();
#endif
    }

    // The order in which CPUs get threads: one hardware thread per core
    // before a second one, spread over the nodes and, within a node, over
    // the L3 caches (positions as fractions of their group, so that taking
    // CPUs in this order spreads them evenly over groups of any size).
    std::vector<std::size_t> spread_order() const {
        const std::size_t n = os_nodes_.size();
        std::vector<std::size_t> smt(n), core_pos(n), cores_in_l3(n), l3_pos(n), l3_in_node(n), node_nr(n);
        std::size_t node = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const bool new_node = i == 0 || os_nodes_[i] != os_nodes_[i - 1];
            const bool new_l3 = new_node || l3s_[i] != l3s_[i - 1];
            const bool new_core = new_l3 || cores_[i] != cores_[i - 1];
            if (i > 0 && new_node) ++node;
            node_nr[i] = node;
            smt[i] = new_core ? 0 : smt[i - 1] + 1;
            core_pos[i] = new_l3 ? 0 : core_pos[i - 1] + (new_core ? 1 : 0);
            l3_pos[i] = new_node ? 0 : l3_pos[i - 1] + (new_l3 ? 1 : 0);
        }
        for (std::size_t i = n; i-- > 0;) {
            const bool last_in_node = i + 1 == n || os_nodes_[i + 1] != os_nodes_[i];
            const bool last_in_l3 = last_in_node || l3s_[i + 1] != l3s_[i];
            cores_in_l3[i] = last_in_l3 ? core_pos[i] + 1 : cores_in_l3[i + 1];
            l3_in_node[i] = last_in_node ? l3_pos[i] + 1 : l3_in_node[i + 1];
        }
        std::vector<std::tuple<std::size_t, double, double, std::size_t, std::size_t>> keys;
        for (std::size_t i = 0; i < n; ++i)
            keys.emplace_back(smt[i], (static_cast<double>(core_pos[i]) + 0.5) / static_cast<double>(cores_in_l3[i]),
                              (static_cast<double>(l3_pos[i]) + 0.5) / static_cast<double>(l3_in_node[i]), node_nr[i],
                              i);
        std::sort(keys.begin(), keys.end());
        std::vector<std::size_t> order;
        for (const auto& k : keys) order.push_back(std::get<4>(k));
        return order;
    }

    // The CPUs of the threads for n active threads (the first n of the
    // spread order, in topology order), their nodes, L3 groups and cores,
    // and the re-pinning of threads that exist.
    void assign_cpus(std::size_t n) {
        std::vector<std::size_t> active(spread_.begin(), spread_.begin() + static_cast<std::ptrdiff_t>(n));
        std::vector<std::size_t> inactive(spread_.begin() + static_cast<std::ptrdiff_t>(n),
                                          spread_.begin() + static_cast<std::ptrdiff_t>(max_threads_));
        std::sort(active.begin(), active.end());
        std::sort(inactive.begin(), inactive.end());
        std::vector<std::size_t> cpu_index(active);
        cpu_index.insert(cpu_index.end(), inactive.begin(), inactive.end());
        node_begin_.clear();
        node_ids_.clear();
        std::size_t nodes = 0;
        for (std::size_t i = 0; i < max_threads_; ++i) {
            ThreadData& td = threads_[i];
            if (i >= n) {  // inactive: by itself
                td.level_node = 0;
                for (std::size_t l = 0; l < kLevels; ++l) td.level_begin[l] = i, td.level_end[l] = i + 1;
                continue;
            }
            const std::size_t c = cpu_index[i], p = i > 0 ? cpu_index[i - 1] : 0;
            const bool new_node = i == 0 || os_nodes_[c] != os_nodes_[p];
            const bool new_l3 = new_node || l3s_[c] != l3s_[p];
            const bool new_core = new_l3 || cores_[c] != cores_[p];
            if (new_node) {
                ++nodes;
                node_begin_.push_back(i);
                node_ids_.push_back(os_nodes_[c]);
            }
            td.level_node = nodes - 1;
            const bool starts[kLevels] = {new_core, new_l3, new_node};
            for (std::size_t l = 0; l < kLevels; ++l)
                td.level_begin[l] = starts[l] ? i : threads_[i - 1].level_begin[l];
        }
        node_begin_.push_back(n);
        for (std::size_t i = n; i-- > 0;) {
            ThreadData& td = threads_[i];
            for (std::size_t l = 0; l < kLevels; ++l) {
                const bool last = i + 1 == n || threads_[i + 1].level_begin[l] != td.level_begin[l];
                td.level_end[l] = last ? i + 1 : threads_[i + 1].level_end[l];
            }
        }
        for (std::size_t i = 0; i < max_threads_; ++i) {
            ThreadData& td = threads_[i];
            const int cpu = cpus_[cpu_index[i]];
            const bool moved = td.cpu != cpu;
            td.cpu = cpu;
#if PMT_POOL_LINUX
            if (threads_created_ && moved && i > 0) pin(td.thread.native_handle(), cpu);  // thread 0: in parallel()
#else
            (void)moved;
#endif
        }
    }

    void create_threads() {
        ThreadData& td0 = threads_[0];
        td0.number = 0;
        td0.pool = this;
        home_ = std::this_thread::get_id();
        for (std::size_t i = 1; i < max_threads_; ++i) {
            ThreadData& td = threads_[i];
            td.number = i;
            td.pool = this;
            td.thread = std::thread(loop, &td);  // throws std::system_error if it fails
#if PMT_POOL_LINUX
            if (!pin(td.thread.native_handle(), td.cpu))
                std::fprintf(stderr, "thread pool: thread %zu not pinned to CPU %d\n", i, td.cpu);
#endif
        }
        threads_created_ = true;
    }

    void wake_all() {
        if (sleeping_.load(std::memory_order_seq_cst) != 0) wake_generation();
    }

    // Pins the calling thread to `cpu`; true if done (never, elsewhere than
    // Linux). *saved: its affinity before, if not null.
    static bool pin_self([[maybe_unused]] int cpu, [[maybe_unused]] Affinity* saved) {
#if PMT_POOL_LINUX
        const pthread_t self = pthread_self();
        if (saved != nullptr && pthread_getaffinity_np(self, sizeof *saved, saved) != 0) return false;
        return pin(self, cpu);
#else
        return false;
#endif
    }
    static void restore_self([[maybe_unused]] const Affinity& saved) {
#if PMT_POOL_LINUX
        pthread_setaffinity_np(pthread_self(), sizeof saved, &saved);
#endif
    }

    // user_f(data, t) on every active thread t; thread 0 is the caller, which
    // runs on thread 0's CPU during the loop. The thread that created the
    // pool (normally the main thread) is pinned there at its first loop and
    // stays pinned (no system calls in later loops; again only when thread
    // 0's CPU changed, after set_active_threads); its affinity is restored
    // when the pool is destroyed. Any other caller is pinned for the loop and
    // restored after it, so it is never left on one CPU.
    void parallel(void (*user_f)(void*, std::size_t), void* data) {
        const int cpu = threads_[0].cpu;
        const bool home = std::this_thread::get_id() == home_;
        Affinity saved{};
        bool restore = false;
        if (home && keep_home_pinned_) {
            if (home_cpu_ != cpu) {
                const bool first = !home_saved_;
                if (pin_self(cpu, first ? &home_affinity_ : nullptr)) {
                    home_saved_ = true;
                    home_cpu_ = cpu;
                } else if (first) {
                    home_cpu_ = cpu;  // refused: do not try again for this CPU
                }
            }
        } else {
            restore = pin_self(cpu, &saved);
        }
        user_data_ = data;
        user_f_ = user_f;
        done_.store(0, std::memory_order_relaxed);
        generation_.fetch_add(1, std::memory_order_seq_cst);
        wake_all();
        user_f(data, 0);
        while (done_.load(std::memory_order_acquire) != max_threads_ - 1) cpu_relax();
        if (restore) restore_self(saved);
    }

    static void loop(ThreadData* arg) {
        ThreadData& td = *arg;
        ThreadPool& tp = *td.pool;
        std::uint32_t seen = 0;
        while (true) {
            std::uint32_t g = tp.generation_.load(std::memory_order_acquire);
            for (unsigned spin = 0; g == seen && spin < kSpinBeforeSleep; ++spin) {
                cpu_relax();
                g = tp.generation_.load(std::memory_order_acquire);
            }
            while (g == seen) {
                tp.sleeping_.fetch_add(1, std::memory_order_seq_cst);
                tp.wait_generation(seen);  // only if still `seen`
                tp.sleeping_.fetch_sub(1, std::memory_order_seq_cst);
                g = tp.generation_.load(std::memory_order_acquire);
            }
            seen = g;
            if (tp.terminating_.load(std::memory_order_relaxed)) return;
            if (td.number < tp.active_) tp.user_f_(tp.user_data_, td.number);
            tp.done_.fetch_add(1, std::memory_order_release);
        }
    }

    // Takes the upper half of victim's remaining range: its first index in
    // *j, the rest becomes thread's range.
    bool steal_from(std::size_t thread, std::size_t victim, std::size_t* j) {
        ThreadData& other = threads_[victim];
        std::uint64_t range = other.range.load(std::memory_order_relaxed), desired = 0;
        do {
            const std::size_t b = begin_of(range), e = end_of(range);
            if (e <= b) return false;
            desired = pack(b, e - (e - b + 1) / 2);
        } while (!other.range.compare_exchange_weak(range, desired, std::memory_order_relaxed));
        const std::size_t first = end_of(desired);
        *j = first;
        threads_[thread].range.store(pack(first + 1, end_of(range)), std::memory_order_relaxed);
        return true;
    }

    // The next index of thread: from its own range, else stolen (core, L3
    // group, node, then other nodes).
    bool find_work(std::size_t thread, std::size_t* j) {
        ThreadData& td = threads_[thread];
        std::uint64_t current = td.range.load(std::memory_order_relaxed);
        while (begin_of(current) < end_of(current)) {
            if (td.range.compare_exchange_weak(current, pack(begin_of(current) + 1, end_of(current)),
                                               std::memory_order_relaxed)) {
                *j = begin_of(current);
                return true;
            }
        }
        const std::size_t n = active_;
        std::size_t prev_begin = thread, prev_end = thread + 1;
        for (std::size_t level = 0; level <= kLevels; ++level) {
            std::size_t begin = 0, end = n;
            if (level < kLevels) {
                begin = std::min(td.level_begin[level], n);
                end = std::min(td.level_end[level], n);
            } else if (!cross_node_) {
                return false;
            }
            const std::size_t size = end > begin ? end - begin : 0;
            for (std::size_t i = 0; i < size; ++i) {
                const std::size_t k = begin + (prev_end - begin + i) % size;
                if (k >= prev_begin && k < prev_end) continue;
                if (steal_from(thread, k, j)) return true;
            }
            prev_begin = begin;
            prev_end = end;
        }
        return false;
    }

    std::vector<int> cpus_;       // allowed CPUs, in topology order
    std::vector<int> os_nodes_;   // per CPU: its node's id
    std::vector<long> l3s_, cores_;
    std::vector<std::size_t> spread_;
    std::size_t max_threads_ = 1, active_ = 1;
    bool cross_node_ = true;
    bool threads_created_ = false;
    std::unique_ptr<ThreadData[]> threads_;
    std::vector<std::size_t> node_begin_;  // per node of the active threads: its first thread (and the end)
    std::vector<int> node_ids_;            // per node: its operating-system id

    // The thread that created the pool, kept on thread 0's CPU between
    // loops (parallel): the CPU it is pinned to (-1: none yet) and its
    // affinity before (if home_saved_). Used only inside loops (busy_).
    std::thread::id home_{};
    int home_cpu_ = -1;
    bool home_saved_ = false;
    bool keep_home_pinned_ = true;
    Affinity home_affinity_{};

    std::atomic<bool> busy_{false};
    alignas(kCacheLine) std::atomic<std::uint32_t> generation_{0};
    alignas(kCacheLine) std::atomic<std::size_t> done_{0};
    alignas(kCacheLine) std::atomic<std::size_t> sleeping_{0};
    std::atomic<bool> terminating_{false};
    void (*user_f_)(void*, std::size_t) = nullptr;
    void* user_data_ = nullptr;
};

#if defined(_MSC_VER)
#pragma warning(pop)
#endif

}  // namespace pmt
