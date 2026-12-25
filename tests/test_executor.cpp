// numa::Topology::custom: the max-tree, the edge sort, a leaffix and the
// filters on an Executor of the caller's (std::thread, started per loop)
// give the same results as on the calling thread alone (Topology::serial),
// the executor runs the loops, and on Linux the ThreadPool is never started.

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <memory>
#include <random>
#include <stdexcept>
#include <span>
#include <string>
#include <thread>
#include <vector>

#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/leaffix.hpp"
#include "pmt/common/connectivity.hpp"
#include "pmt/common/image.hpp"
#include "pmt/filter/direct.hpp"
#include "pmt/filter/subtractive.hpp"
#include "pmt/maxtree.hpp"
#include "pmt/parallel/numa.hpp"

namespace {

using namespace pmt;
using Index = std::uint32_t;

int failures = 0;

void expect(bool cond, const std::string& what) {
    if (!cond) {
        ++failures;
        std::cerr << "FAIL: " << what << '\n';
    }
}

// Starts `threads` std::threads per loop, which take the indices one by one;
// a loop inside a loop runs on the calling thread.
class ThreadExecutor final : public numa::Executor {
public:
    explicit ThreadExecutor(unsigned threads) : threads_(threads) {}

    void parallel_for(std::span<const std::size_t> split, void (*f)(void*, std::size_t),
                      void* context) const override {
        run(split.front(), split.back(), f, context);
    }

    mutable std::atomic<std::size_t> loops{0}, nested{0};

private:
    void run(std::size_t begin, std::size_t end, void (*f)(void*, std::size_t), void* context) const {
        if (inside_) {
            ++nested;
            for (std::size_t j = begin; j < end; ++j) f(context, j);
            return;
        }
        ++loops;
        std::atomic<std::size_t> next{begin};
        std::vector<std::thread> workers;
        for (unsigned t = 0; t < threads_; ++t)
            workers.emplace_back([&] {
                inside_ = true;
                for (std::size_t j; (j = next++) < end;) f(context, j);
                inside_ = false;
            });
        for (std::thread& w : workers) w.join();
    }

    static inline thread_local bool inside_ = false;  // a flag, no data
    unsigned threads_;
};

template <class T>
Image<T> noise(const Shape& shape, int levels, std::uint64_t seed) {
    Image<T> image(shape);
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> value(0, levels - 1);
    for (T& v : image.data) v = static_cast<T>(value(rng));
    return image;
}

// The area opening and the subtractive area filter on `topology`.
template <class T>
std::vector<T> area_filters(const Image<T>& image, Connectivity conn, Index lambda,
                            const std::shared_ptr<const numa::Topology>& topology) {
    const std::size_t n = image.data.size();
    const auto parent = maxtree<Index>(image.view(), conn, 0, *topology);
    const auto edges_buffer = sort_edges<Index>(std::span<const Index>(parent.data(), n), *topology);
    const std::span<const TreeEdge<Index>> edges(edges_buffer.data(), n);
    std::vector<Index> area(n);
    leaffix<Index>(
        edges, std::span<Index>(area), [](Index) { return Index{1}; }, [](Index a, Index b) { return a + b; },
        topology);
    const std::span<const T> f(image.data);
    const Index lam = std::min<Index>(lambda, static_cast<Index>(n));
    const auto kept = [&](Index v) { return area[v] >= lam; };
    std::vector<T> out(2 * n);
    direct_filter_increasing<T, Index>(f, edges, kept, std::span<T>(out.data(), n), topology);
    std::vector<T> check(n);
    direct_filter<T, Index>(f, edges, [&](Index v) { return kept(v) || parent[v] == v; },
                            std::span<T>(check), topology);
    expect(std::equal(check.begin(), check.end(), out.begin()), "direct_filter = direct_filter_increasing");
    subtractive_filter<T, Index>(f, std::span<const Index>(parent.data(), n), edges, kept,
                                 std::span<T>(out.data() + n, n), topology);
    return out;
}

template <class T>
void check(const Shape& shape, Connectivity conn, int levels, std::uint64_t seed, unsigned threads) {
    const auto executor = std::make_shared<const ThreadExecutor>(threads);
    const auto custom = numa::Topology::custom(executor, static_cast<int>(threads));
    const Image<T> image = noise<T>(shape, levels, seed);
    const std::string what = std::to_string(shape.size[0]) + "x" + std::to_string(shape.size[1]) + "x" +
                             std::to_string(shape.size[2]) + ", " + std::to_string(threads) + " threads";
    const auto expected = area_filters(image, conn, 20, numa::Topology::serial());
    const auto got = area_filters(image, conn, 20, custom);
    expect(got == expected, "custom executor = serial: " + what);
    expect(executor->loops > 0, "the custom executor runs the loops: " + what);
}

#ifdef __linux__
std::size_t process_threads() {
    std::size_t n = 0;
    for ([[maybe_unused]] const auto& entry : std::filesystem::directory_iterator("/proc/self/task")) ++n;
    return n;
}
#endif

}  // namespace

int main() {
    expect(numa::Topology::custom(std::make_shared<const ThreadExecutor>(2), 0)->concurrency() == 1,
           "at least one thread");
    bool threw = false;
    try {
        numa::Topology::custom(nullptr, 2);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    expect(threw, "no executor throws");

    for (unsigned threads : {1u, 3u, 8u}) {
        check<std::uint8_t>(Shape{{300, 220, 1}}, Connectivity::C4, 256, 1, threads);
        check<float>(Shape{{300, 220, 1}}, Connectivity::C8, 1 << 20, 2, threads);
        check<std::int64_t>(Shape{{40, 30, 20}}, Connectivity::C6, 50, 3, threads);
        check<std::uint16_t>(Shape{{40, 30, 20}}, Connectivity::C26, 4, 4, threads);
    }
#ifdef __linux__
    expect(process_threads() == 1, "the thread pool is not started");
#endif
    if (failures == 0) std::cout << "test_executor: all passed\n";
    return failures == 0 ? 0 : 1;
}
