#include "support/noise.hpp"

#include "pmt/common/random.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>
#include <cstddef>
#include <utility>
#include <vector>

#include "pmt/parallel/numa.hpp"

namespace pmt {

namespace {

using Complex = std::complex<double>;

// f(begin, end) for every chunk of [0, n), in parallel on the thread pool.
template <class F>
void for_chunks(std::size_t n, F&& f) {
    constexpr std::size_t kChunk = std::size_t{1} << 14;
    numa::Topology::system()->parallel_for((n + kChunk - 1) / kChunk, [&](std::size_t c) {
        f(c * kChunk, std::min(n, (c + 1) * kChunk));
    });
}

// exp(-2 pi i k / n) for k in [0, n / 2): the twiddle factors of a
// transform of length n, each computed directly (no accumulated rounding).
std::vector<Complex> twiddle_table(std::size_t n) {
    std::vector<Complex> table(n / 2);
    for (std::size_t k = 0; k < table.size(); ++k)
        table[k] = std::polar(1.0, -2 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(n));
    return table;
}

// Unnormalized DFT of `values` (length n, a power of two; inverse: the
// conjugate twiddles), in place, by the Stockham method with decimation in
// frequency: each pass halves the sub-transform length `span` and doubles
// the number of interleaved sub-transforms `count`, moving the data between
// `values` and `scratch` (length n), so no bit-reversal pass is needed.
// The method: the Stockham autosort FFT, as in C. Van Loan, Computational
// Frameworks for the Fast Fourier Transform (SIAM, 1992), section 1.7, after
// W. T. Cochran et al., "What is the fast Fourier transform?", Proc. IEEE
// 55(10), 1967.
void fft(std::vector<Complex>& values, std::vector<Complex>& scratch, const std::vector<Complex>& twiddles, bool inverse) {
    const std::size_t n = values.size();
    Complex* from = values.data();
    Complex* to = scratch.data();
    for (std::size_t span = n, count = 1; span > 1; span /= 2, count *= 2) {
        const std::size_t half = span / 2;
        for (std::size_t p = 0; p < half; ++p) {
            const Complex t = inverse ? std::conj(twiddles[p * count]) : twiddles[p * count];
            const Complex* top = from + count * p;
            const Complex* bottom = from + count * (p + half);
            Complex* even = to + count * (2 * p);
            Complex* odd = even + count;
            for (std::size_t q = 0; q < count; ++q) {
                even[q] = top[q] + bottom[q];
                odd[q] = (top[q] - bottom[q]) * t;
            }
        }
        std::swap(from, to);
    }
    if (from != values.data()) std::copy(from, from + n, values.data());
}

// FFT along one axis of a 3D array (x-fastest layout), parallel over lines.
void fft_axis(std::vector<Complex>& data, const Shape& s, int axis, bool inverse) {
    const auto& sz = s.size;
    const std::size_t n = static_cast<std::size_t>(sz[axis]);
    if (n == 1) return;
    const std::size_t stride = axis == 0 ? 1 : axis == 1 ? sz[0] : static_cast<std::size_t>(sz[0]) * sz[1];
    const int a1 = axis == 0 ? 1 : 0, a2 = axis == 2 ? 1 : 2;  // the other two axes
    const std::size_t lines = static_cast<std::size_t>(sz[a1]) * sz[a2];
    const std::vector<Complex> twiddles = twiddle_table(n);
    numa::Topology::system()->parallel_for(lines, [&](std::size_t line) {
        std::array<std::size_t, 3> c{0, 0, 0};
        c[a1] = line % sz[a1];
        c[a2] = line / sz[a1];
        const std::size_t base = c[0] + sz[0] * (c[1] + static_cast<std::size_t>(sz[1]) * c[2]);
        std::vector<Complex> buf(n), scratch(n);
        for (std::size_t i = 0; i < n; ++i) buf[i] = data[base + i * stride];
        fft(buf, scratch, twiddles, inverse);
        for (std::size_t i = 0; i < n; ++i) data[base + i * stride] = buf[i];
    });
}

double frequency(int k, int n) { return (k <= n / 2 ? k : k - n) / static_cast<double>(n); }

}  // namespace

Image<float> power_law_noise(const Shape& shape, double beta, std::uint64_t seed) {
    for (int s : shape.size)
        if (s <= 0 || !std::has_single_bit(static_cast<unsigned>(s)))
            throw std::invalid_argument("power_law_noise: extents must be powers of two");

    // White noise: pair j of normal values fills elements 2j and 2j + 1, in
    // parallel (counter-based, so the same for any thread count).
    std::vector<Complex> data(shape.count());
    const Random random(seed);
    const std::size_t n = data.size();
    for_chunks((n + 1) / 2, [&](std::size_t begin, std::size_t end) {
        for (std::size_t j = begin; j < end; ++j) {
            const auto [a, b] = random.normal(j);
            data[2 * j] = a;
            if (2 * j + 1 < n) data[2 * j + 1] = b;
        }
    });

    for (int axis = 0; axis < 3; ++axis) fft_axis(data, shape, axis, false);
    const auto& sz = shape.size;
    numa::Topology::system()->parallel_for(static_cast<std::size_t>(sz[1]) * sz[2], [&](std::size_t yz) {
        const int y = static_cast<int>(yz % sz[1]), z = static_cast<int>(yz / sz[1]);
        const double fy = frequency(y, sz[1]), fz = frequency(z, sz[2]);
        for (int x = 0; x < sz[0]; ++x) {
            const double fx = frequency(x, sz[0]);
            const double f2 = fx * fx + fy * fy + fz * fz;
            data[x + sz[0] * yz] *= f2 > 0 ? std::pow(f2, -beta / 4) : 0.0;  // |f|^(-beta/2)
        }
    });
    for (int axis = 0; axis < 3; ++axis) fft_axis(data, shape, axis, true);

    Image<float> out(shape);
    for_chunks(data.size(), [&](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) out.data[i] = static_cast<float>(data[i].real());
    });
    return out;
}

Image<std::uint16_t> quantize_u16(const Image<float>& image) {
    const std::size_t n = image.data.size();
    Image<std::uint16_t> out(image.shape);
    if (n == 0) return out;
    // Minimum and maximum: per chunk, then over the chunks.
    constexpr std::size_t kChunk = std::size_t{1} << 16;
    const std::size_t chunks = (n + kChunk - 1) / kChunk;
    std::vector<std::pair<float, float>> bounds(chunks);
    numa::Topology::system()->parallel_for(chunks, [&](std::size_t c) {
        const auto first = image.data.begin() + static_cast<std::ptrdiff_t>(c * kChunk);
        const auto last = image.data.begin() + static_cast<std::ptrdiff_t>(std::min(n, (c + 1) * kChunk));
        const auto [l, h] = std::minmax_element(first, last);
        bounds[c] = {*l, *h};
    });
    float lo = bounds[0].first, hi = bounds[0].second;
    for (const auto& [l, h] : bounds) lo = std::min(lo, l), hi = std::max(hi, h);
    const double min = lo, range = hi - lo;
    for_chunks(n, [&](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i)
            out.data[i] = range > 0 ? static_cast<std::uint16_t>(std::lround((image.data[i] - min) / range * 65535.0)) : 0;
    });
    return out;
}

}  // namespace pmt
