#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <memory>
#include <mutex>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>


#include "pmt/parallel/thread_pool.hpp"

namespace pmt::numa {

// For printing (benchmarks, apps): what runs the parallel loops.
inline constexpr const char* parallel_backend() {
    return PMT_POOL_LINUX ? "thread pool (pinned, NUMA nodes from /sys)" : "thread pool (not pinned, one node)";
}

// Threads available to parallel loops: those of ThreadPool::instance().
inline std::size_t available_threads() { return ThreadPool::instance().max_threads(); }

// What runs a Topology's loops. parallel_for calls f(context, j) for every j
// in [split.front(), split.back()), in parallel, node i's indices [split[i],
// split[i + 1]) first on node i's threads, and returns when all are done.
// f does not throw. A loop inside a loop runs on the calling thread alone.
// Topology::custom runs the library on an Executor of the caller's.
class Executor {
public:
    virtual ~Executor() = default;
    virtual void parallel_for(std::span<const std::size_t> split, void (*f)(void*, std::size_t),
                              void* context) const = 0;
};

// The process's ThreadPool as an Executor: nodes are the pool's NUMA nodes
// when their numbers match, else equal groups of its threads.
class PoolExecutor final : public Executor {
public:
    void parallel_for(std::span<const std::size_t> split, void (*f)(void*, std::size_t),
                      void* context) const override {
        ThreadPool::instance().for_split(split, f, context);
    }
};

// Everything on the calling thread, in order.
class SerialExecutor final : public Executor {
public:
    void parallel_for(std::span<const std::size_t> split, void (*f)(void*, std::size_t),
                      void* context) const override {
        for (std::size_t j = split.front(); j < split.back(); ++j) f(context, j);
    }
};

// The NUMA nodes work is spread over, and the Executor that runs each node's
// loops on its threads.
class Topology {
public:
    // The machine's NUMA nodes: those of ThreadPool's active threads (pool()).
    static std::shared_ptr<const Topology> system() { return pool(); }

    // The nodes of ThreadPool::instance()'s active threads (operating-system
    // ids: pages are placed on them), loops on the pool. A new Topology when
    // the pool's active threads changed (ThreadLimit).
    static std::shared_ptr<const Topology> pool() {
        static std::mutex mutex;
        static std::shared_ptr<const Topology> cached;
        static std::size_t cached_threads = 0;
        ThreadPool& p = ThreadPool::instance();
        const std::lock_guard<std::mutex> lock(mutex);
        if (!cached || cached_threads != p.active_threads()) {
            std::vector<Node> nodes;
            for (std::size_t i = 0; i < p.nodes(); ++i)
                nodes.push_back({p.node_id(i), static_cast<int>(p.node_begin(i + 1) - p.node_begin(i))});
            cached.reset(new Topology(std::move(nodes), std::make_shared<const PoolExecutor>()));
            cached_threads = p.active_threads();
        }
        return cached;
    }

    // `n` nodes that are not bound to hardware, each with an equal share of
    // the pool's active threads (at least one; with more nodes than threads,
    // the threads are shared). Lets the multi-node code paths run, and be
    // tested, on any machine.
    static std::shared_ptr<const Topology> virtual_nodes(std::size_t n) {
        n = std::max<std::size_t>(n, 1);
        const std::size_t threads = ThreadPool::instance().active_threads();
        const int per_node = static_cast<int>(std::max<std::size_t>(1, threads / n));
        std::vector<Node> nodes(n, Node{-1, per_node});
        return std::shared_ptr<const Topology>(new Topology(std::move(nodes), std::make_shared<const PoolExecutor>()));
    }

    // One node of one thread: every loop on the calling thread, in order.
    static std::shared_ptr<const Topology> serial() {
        static const std::shared_ptr<const Topology> topology(
            new Topology({Node{-1, 1}}, std::make_shared<const SerialExecutor>()));
        return topology;
    }

    // One node of `num_threads` threads (at least 1) whose loops run on
    // `executor`: the caller's own, such as one on std::for_each with
    // std::execution::par, OpenMP or TBB, in place of ThreadPool. Its
    // parallel_for must return only when all calls of f are done, and may be
    // called from inside f: running such a call on the calling thread is
    // enough. The work is split for `num_threads` threads, the number the
    // executor runs on (pmt starts none). ThreadPool is not started unless
    // the caller uses it elsewhere.
    static std::shared_ptr<const Topology> custom(std::shared_ptr<const Executor> executor, int num_threads) {
        if (!executor) throw std::invalid_argument("Topology::custom: no executor");
        return std::shared_ptr<const Topology>(
            new Topology({Node{-1, std::max(num_threads, 1)}}, std::move(executor)));
    }

    // The executor its loops run on.
    const Executor& executor() const noexcept { return *executor_; }

    std::size_t size() const noexcept { return nodes_.size(); }

    // The operating system's id for node i, or -1 if it is not bound to one.
    int node_id(std::size_t i) const noexcept { return nodes_[i].id; }

    // Number of threads node i runs work on.
    int concurrency(std::size_t i) const noexcept { return nodes_[i].concurrency; }

    // Total number of threads over all nodes.
    int concurrency() const noexcept {
        int total = 0;
        for (const Node& node : nodes_) total += node.concurrency;
        return total;
    }

    // Splits [0, n) into one contiguous range per node, in proportion to the
    // nodes' thread counts: node i gets [split[i], split[i + 1]).
    std::vector<std::size_t> split(std::size_t n) const {
        std::vector<std::size_t> s(nodes_.size() + 1, 0);
        const auto total = static_cast<std::size_t>(concurrency());
        std::size_t sum = 0;
        for (std::size_t i = 0; i < nodes_.size(); ++i) {
            sum += static_cast<std::size_t>(nodes_[i].concurrency);
            s[i + 1] = n * sum / total;
        }
        return s;
    }

    // Calls f(j) for every j in [split.front(), split.back()), in parallel:
    // node i's indices [split[i], split[i + 1]) start on node i's threads,
    // one call per index, balanced by work stealing. f must be safe to call
    // concurrently; the first exception it throws is rethrown here.
    template <typename F>
    void parallel_for(std::span<const std::size_t> split, F&& f) const {
        on_executor_call(f, [&](void (*g)(void*, std::size_t), void* context) {
            executor_->parallel_for(split, g, context);
        });
    }

    // parallel_for over [0, n) split by split(n).
    template <typename F>
    void parallel_for(std::size_t n, F&& f) const {
        const std::vector<std::size_t> s = split(n);
        parallel_for(std::span<const std::size_t>(s), std::forward<F>(f));
    }

    // Calls f(begin, end) for consecutive ranges of [0, n) of 2^14 indices
    // (the last one shorter), in parallel.
    template <typename F>
    void for_ranges(std::size_t n, F&& f) const {
        constexpr std::size_t kChunk = std::size_t{1} << 14;
        parallel_for((n + kChunk - 1) / kChunk, [&](std::size_t c) { f(c * kChunk, std::min(n, (c + 1) * kChunk)); });
    }

private:
    // Runs run(g, context) on the executor, where g(context, j) calls f(j):
    // the first exception f throws is rethrown here.
    template <typename F, typename Run>
    static void on_executor_call(F& f, Run&& run) {
        struct Context {
            std::remove_reference_t<F>* f = nullptr;
            std::atomic<bool> failed{false};
            std::exception_ptr error = nullptr;
        } context;
        context.f = &f;
        run(
            [](void* c, std::size_t j) {
                Context& ctx = *static_cast<Context*>(c);
                try {
                    (*ctx.f)(j);
                } catch (...) {
                    if (!ctx.failed.exchange(true)) ctx.error = std::current_exception();
                }
            },
            &context);
        if (context.error) std::rethrow_exception(context.error);
    }

    struct Node {
        int id;
        int concurrency;
    };

    Topology(std::vector<Node> nodes, std::shared_ptr<const Executor> executor)
        : nodes_(std::move(nodes)), executor_(std::move(executor)) {}

    std::vector<Node> nodes_;
    std::shared_ptr<const Executor> executor_;
};

// Limits the active threads of ThreadPool::instance() while it lives
// (restored at the end). Topology::system() then has that many.
class ThreadLimit {
public:
    explicit ThreadLimit(std::size_t threads) {
        ThreadPool& pool = ThreadPool::instance();
        previous_ = pool.active_threads();
        pool.set_active_threads(std::max<std::size_t>(threads, 1));
    }
    ~ThreadLimit() { ThreadPool::instance().set_active_threads(previous_); }
    ThreadLimit(const ThreadLimit&) = delete;
    ThreadLimit& operator=(const ThreadLimit&) = delete;

private:
    std::size_t previous_ = 0;
};

}  // namespace pmt::numa
