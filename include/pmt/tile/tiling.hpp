#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "pmt/common/image.hpp"

namespace pmt {

namespace detail {
inline int ceil_div(int a, int b) { return (a + b - 1) / b; }
}  // namespace detail

// Axis-aligned block of an image: [origin, origin + size) on each axis.
struct Box {
    std::array<int, 3> origin{0, 0, 0};
    Shape shape;
};

// Largest tile that fits 16-bit indices: indices 0 .. 65534 address pixels,
// 65535 is left free as a sentinel, so a tile holds fewer than 2^16 pixels.
inline constexpr std::size_t kMaxTilePixels16 = 65535;

// Cuts across x are put at multiples of this many pixels: whole 64-byte
// cache lines for 2-byte values, and for 4- and 8-byte values and parents.
inline constexpr int kTileXAlign = 32;

// Splits `image` into a grid of cx x cy x cz tiles of at most `max_pixels`
// pixels each. Tiles are returned in x-fastest order. Along y and z, tile
// extents differ by at most one. Along x, if cx <= ceil(nx / x_align), every
// tile but the last is a multiple of x_align wide (cuts on cache lines, as
// image rows start on one when nx is a multiple of x_align); otherwise the
// extents differ by at most one.
//
// The grid minimizes the pixels on the cuts between tiles, which become the
// boundary nodes and glue edges of the partition and part max-trees, with the cuts
// across x weighted:
//   cost = wx (cx - 1) ny nz + (cy - 1) nx nz + (cz - 1) nx ny
// A pixel on a cut across x lies on its own cache line in every pass over the
// whole image (copying a tile out, writing its parents back, the boundary
// step), the others in runs along x. So wx = 2 for 3D images: tiles about
// twice as long in x (64x32x28 in 128x128x256).
// Against 32x42x42 there, 64-wide tiles took about 0.97 of the time on
// average over 16 runs (single runs 0.82 to 1.10). In 2D the shape made no
// measurable difference (aspect 1:3 to 4:1 within 3%), so wx = 1 there: the
// least boundary, with tile widths on cache lines (256x227 in 2048x2048;
// aligned cuts took about 0.975 of the time of unaligned 341x186 over 12
// runs). Ties: wider tiles along x, then along y (64x32x28 rather than
// 64x25x36, which has the same cost and took the same time), then fewer
// tiles.
inline std::vector<Box> make_tiles(const Shape& image, std::size_t max_pixels = kMaxTilePixels16,
                                   int x_align = kTileXAlign) {
    if (max_pixels == 0) throw std::invalid_argument("make_tiles: max_pixels must be positive");
    if (x_align <= 0) throw std::invalid_argument("make_tiles: x_align must be positive");
    for (int s : image.size)
        if (s <= 0) throw std::invalid_argument("make_tiles: empty image");

    const auto& n = image.size;
    // The counts along an axis worth trying: the smallest count for each tile
    // extent (about 2 sqrt(n) of them), with that extent.
    auto counts = [](int len) {
        std::vector<std::array<int, 2>> out;  // {count, extent}
        for (int c = 1; c <= len;) {
            const int e = detail::ceil_div(len, c);
            out.push_back({c, e});
            if (e == 1) break;
            c = detail::ceil_div(len, e - 1);
        }
        return out;
    };
    // Along x, up to `units` tiles: whole units of x_align pixels per tile
    // (the last tile takes the rest), so the cuts are at multiples of x_align;
    // more tiles than units: an even split, as on the other axes.
    const int units = detail::ceil_div(n[0], x_align);
    // Widest tile for c <= units tiles of whole units: tile i ends at unit
    // floor((i + 1) u / c). With u = q c + r and r > 0, the last tile has q + 1
    // units (cut at nx) and r - 1 of the others have q + 1, the rest q.
    auto widest = [&](int c) {
        const long long a = x_align, u = units, q = u / c, r = u % c;
        const long long last = n[0] - a * ((c - 1) * u / c);
        const long long others = c == 1 ? 0 : a * (q + (r >= 2 ? 1 : 0));
        return static_cast<int>(std::max(last, others));
    };
    const auto ys = counts(n[1]);
    const double wx = n[2] > 1 ? 2.0 : 1.0;
    const double nx = n[0], ny = n[1], nz = n[2];

    std::array<int, 3> count{0, 0, 0};
    double best_cost = 0;
    std::size_t best_tiles = 0;
    int best_ex = 0, best_ey = 0;
    // Tries cx tiles of at most ex pixels along x with every count along y
    // (and the fewest z cuts that fit). Counts come in increasing order: once
    // the x cuts alone cost more than the best grid, no later count wins.
    auto try_x = [&](int cx, int ex) {
        if (count[0] != 0 && wx * (cx - 1) * ny * nz > best_cost) return false;
        for (const auto& [cy, ey] : ys) {
            const std::size_t area = static_cast<std::size_t>(ex) * static_cast<std::size_t>(ey);
            if (area > max_pixels) continue;
            const auto ez_max = static_cast<int>(std::min<std::size_t>(max_pixels / area, static_cast<std::size_t>(n[2])));
            const int cz = detail::ceil_div(n[2], ez_max);
            const double cost = wx * (cx - 1) * ny * nz + (cy - 1) * nx * nz + (cz - 1) * nx * ny;
            const std::size_t tiles = static_cast<std::size_t>(cx) * static_cast<std::size_t>(cy) * static_cast<std::size_t>(cz);
            // Ties: wider tiles along x, then along y, then fewer tiles.
            const bool better =
                count[0] == 0 || cost < best_cost ||
                (cost == best_cost &&
                 (ex > best_ex || (ex == best_ex && (ey > best_ey || (ey == best_ey && tiles < best_tiles)))));
            if (better) count = {cx, cy, cz}, best_cost = cost, best_tiles = tiles, best_ex = ex, best_ey = ey;
        }
        return true;
    };
    // Every count of whole units (the widest tile is not monotone in it),
    // then the even splits.
    bool go = true;
    for (int c = 1; c <= units && go; ++c) go = try_x(c, widest(c));
    if (go)
        for (const auto& [c, e] : counts(n[0]))
            if (c > units && !try_x(c, e)) break;
    // count[0] > 0: one pixel per tile always fits (max_pixels >= 1).

    // Tile i on an axis of length n split in k parts covers [i*n/k, (i+1)*n/k);
    // along x with whole units, [a*i*u/k, a*(i+1)*u/k) (a = x_align, u =
    // units), cut at n.
    auto bound = [&](int d, int i) {
        if (d == 0 && count[0] <= units)
            return static_cast<int>(std::min<long long>(
                n[0], static_cast<long long>(x_align) * (static_cast<long long>(i) * units / count[0])));
        return static_cast<int>(static_cast<long long>(i) * image.size[d] / count[d]);
    };
    std::vector<Box> tiles;
    tiles.reserve(static_cast<std::size_t>(count[0]) * count[1] * count[2]);
    for (int k = 0; k < count[2]; ++k)
        for (int j = 0; j < count[1]; ++j)
            for (int i = 0; i < count[0]; ++i) {
                Box b;
                const std::array<int, 3> idx{i, j, k};
                for (int d = 0; d < 3; ++d) {
                    b.origin[d] = bound(d, idx[d]);
                    b.shape.size[d] = bound(d, idx[d] + 1) - b.origin[d];
                }
                tiles.push_back(b);
            }
    return tiles;
}

}  // namespace pmt
