// Tests common/random.hpp: mul_high64 against a reference, the ranges and the
// moments of uniform_below, uniform_01 and normal_pair, streams and seeds
// that differ, Random::engine with std::shuffle, and power_law_noise, which
// draws its white noise in parallel: the same image for any thread count, and
// zero mean.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>

#include "pmt/common/random.hpp"
#include "pmt/parallel/numa.hpp"
#include "support/noise.hpp"

#define CHECK(cond)                                                          \
    do {                                                                     \
        if (!(cond)) {                                                       \
            std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__,     \
                         __LINE__, #cond);                                   \
            std::exit(1);                                                    \
        }                                                                    \
    } while (0)

using namespace pmt;

namespace {

// The high word of a * b by schoolbook multiplication on 16-bit digits.
std::uint64_t mul_high_reference(std::uint64_t a, std::uint64_t b) {
    std::uint64_t r[8] = {};
    for (int i = 0; i < 4; ++i) {
        std::uint64_t carry = 0;
        for (int j = 0; j < 4; ++j) {
            const std::uint64_t t = ((a >> (16 * i)) & 0xFFFF) * ((b >> (16 * j)) & 0xFFFF) + r[i + j] + carry;
            r[i + j] = t & 0xFFFF;
            carry = t >> 16;
        }
        r[i + 4] += carry;
    }
    return r[4] | r[5] << 16 | r[6] << 32 | r[7] << 48;
}

void test_mul_high() {
    const Random random(1);
    const std::uint64_t edge[] = {0, 1, 2, 0xFFFFFFFFu, 0x100000000u, ~std::uint64_t{0}, ~std::uint64_t{0} - 1};
    for (std::uint64_t a : edge)
        for (std::uint64_t b : edge) CHECK(mul_high64(a, b) == mul_high_reference(a, b));
    for (std::uint64_t i = 0; i < 100000; ++i) {
        const std::uint64_t a = random.bits(2 * i), b = random.bits(2 * i + 1);
        CHECK(mul_high64(a, b) == mul_high_reference(a, b));
    }
}

void test_uniform() {
    const Random random(2);
    constexpr std::uint64_t kN = 1000000;
    for (std::uint64_t n : {std::uint64_t{1}, std::uint64_t{7}, std::uint64_t{1000}, ~std::uint64_t{0}}) {
        for (std::uint64_t i = 0; i < 1000; ++i) CHECK(random.below(i, n) < n);
    }
    CHECK(uniform_below(~std::uint64_t{0}, 10) == 9);
    CHECK(uniform_below(0, 10) == 0);
    CHECK(uniform_01(0) == 0.0 && uniform_01(~std::uint64_t{0}) < 1.0);

    // Every bucket of 16 within 5 standard deviations; mean of [0, 1) near 1/2.
    std::vector<std::uint64_t> count(16, 0);
    double sum = 0;
    for (std::uint64_t i = 0; i < kN; ++i) {
        ++count[random.below(i, 16)];
        sum += random.uniform(i + kN);
    }
    for (std::uint64_t c : count) CHECK(std::abs(static_cast<double>(c) - kN / 16.0) < 5 * std::sqrt(kN / 16.0));
    CHECK(std::abs(sum / kN - 0.5) < 5 * std::sqrt(1.0 / 12 / kN));
}

void test_normal() {
    const Random random(3);
    constexpr std::uint64_t kPairs = 500000;
    double s1 = 0, s2 = 0, s4 = 0, cross = 0;
    for (std::uint64_t i = 0; i < kPairs; ++i) {
        const auto [a, b] = random.normal(i);
        CHECK(std::isfinite(a) && std::isfinite(b));
        s1 += a + b;
        s2 += a * a + b * b;
        s4 += a * a * a * a + b * b * b * b;
        cross += a * b;
    }
    const double n = 2.0 * kPairs;
    CHECK(std::abs(s1 / n) < 0.01);
    CHECK(std::abs(s2 / n - 1) < 0.01);
    CHECK(std::abs(s4 / n - 3) < 0.05);
    CHECK(std::abs(cross / kPairs) < 0.01);
    // Words that give a point outside the disc (or its centre): redrawn.
    for (std::uint64_t w : {std::uint64_t{0}, ~std::uint64_t{0}, std::uint64_t{1} << 63}) {
        const auto [a, b] = normal_pair(w, w);
        CHECK(std::isfinite(a) && std::isfinite(b));
    }
}

void test_streams() {
    const Random a(5), b(6), c(5, 1), a2(5);
    std::size_t same_b = 0, same_c = 0;
    for (std::uint64_t i = 0; i < 1000; ++i) {
        CHECK(a.bits(i) == a2.bits(i));
        same_b += a.bits(i) == b.bits(i);
        same_c += a.bits(i) == c.bits(i);
    }
    CHECK(same_b == 0 && same_c == 0);

    std::vector<int> v(1000);
    std::iota(v.begin(), v.end(), 0);
    auto w = v;
    auto e1 = a.engine(), e2 = a.engine();
    std::shuffle(v.begin(), v.end(), e1);
    std::shuffle(w.begin(), w.end(), e2);
    CHECK(v == w);
    CHECK(!std::is_sorted(v.begin(), v.end()));
    std::sort(v.begin(), v.end());
    for (int i = 0; i < 1000; ++i) CHECK(v[static_cast<std::size_t>(i)] == i);
}

void test_noise_threads() {
    const Shape shape{{64, 32, 8}};
    Image<float> one(shape), all(shape);
    {
        pmt::numa::ThreadLimit limit(1);
        one = power_law_noise(shape, 2.0, 11);
    }
    all = power_law_noise(shape, 2.0, 11);
    CHECK(one.data == all.data);
    const Image<float> other = power_law_noise(shape, 2.0, 12);
    CHECK(one.data != other.data);
    // Zero mean (the DC term removed), up to the rounding of the float values
    // (about 1e-7 of the largest).
    double mean = 0, largest = 0;
    for (float v : all.data) {
        mean += v;
        largest = std::max(largest, static_cast<double>(std::abs(v)));
    }
    mean /= static_cast<double>(all.data.size());
    CHECK(largest > 0 && std::abs(mean) < 1e-8 * largest);
    const Shape odd{{1, 1, 1}};  // one element: the second value of the pair is dropped
    CHECK(power_law_noise(odd, 2.0, 1).data.size() == 1);
}

}  // namespace

int main() {
    test_mul_high();
    test_uniform();
    test_normal();
    test_streams();
    test_noise_threads();
    std::printf("all random tests passed\n");
    return EXIT_SUCCESS;
}
