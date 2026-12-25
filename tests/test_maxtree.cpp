// Tests: tiling, and max-trees against a brute-force definition.

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <span>
#include <string>
#include <type_traits>
#include <typeinfo>
#include <vector>

#include "pmt/common/connectivity.hpp"
#include "pmt/tile/tile_maxtree.hpp"
#include "pmt/tile/tile_maxtrees.hpp"
#include "pmt/tile/tiling.hpp"
#include "support/noise.hpp"
#include "support/maxtree_union_find.hpp"
#include "support/verify.hpp"

using namespace pmt;

namespace {

int failures = 0;

void expect(bool cond, const std::string& what) {
    if (!cond) {
        ++failures;
        std::cerr << "FAIL: " << what << '\n';
    }
}

// Connected component of {q : f[q] >= f[p]} containing p, as a membership mask.
template <class T>
std::vector<char> level_component(std::span<const T> f, const Shape& s, Connectivity c, std::size_t p) {
    std::vector<char> in(f.size(), 0);
    const int w = s.size[0], h = s.size[1], d = s.size[2];
    std::queue<std::size_t> q;
    q.push(p);
    in[p] = 1;
    while (!q.empty()) {
        const std::size_t u = q.front();
        q.pop();
        const int x = static_cast<int>(u % w), y = static_cast<int>(u / w % h), z = static_cast<int>(u / w / h);
        for (const Offset& o : neighbor_offsets(c)) {
            const int nx = x + o.dx, ny = y + o.dy, nz = z + o.dz;
            if (nx < 0 || ny < 0 || nz < 0 || nx >= w || ny >= h || nz >= d) continue;
            const std::size_t v = nx + static_cast<std::size_t>(w) * (ny + static_cast<std::size_t>(h) * nz);
            if (!in[v] && f[v] >= f[p]) in[v] = 1, q.push(v);
        }
    }
    return in;
}

// The max-tree is determined by: for every pixel p, its node (node_tree: the
// pixels joined to p by parent links between equal values) holds exactly the
// pixels of p's level component with value f[p], and the node's subtree holds
// exactly that level component.
template <class T, class Index>
bool matches_brute_force(std::span<const T> f, const Shape& s, Connectivity c, const MaxTree<Index>& t) {
    const std::size_t n = f.size();
    const auto nodes = node_tree<T, Index>(f, t.parent);
    if (nodes.empty()) return false;
    auto node = [&](std::size_t p) { return std::size_t{nodes[p].first}; };
    auto node_parent = [&](std::size_t a) { return std::size_t{nodes[a].second}; };
    for (std::size_t p = 0; p < n; ++p) {
        const auto comp = level_component(f, s, c, p);
        const std::size_t np = node(p);
        for (std::size_t q = 0; q < n; ++q) {
            const bool same_node = node(q) == np;
            if (same_node != (comp[q] && f[q] == f[p])) return false;
            bool in_subtree = false;  // is np an ancestor-or-self of node(q)?
            for (std::size_t a = node(q);; a = node_parent(a)) {
                if (a == np) { in_subtree = true; break; }
                if (node_parent(a) == a) break;
            }
            if (in_subtree != static_cast<bool>(comp[q])) return false;
        }
    }
    return true;
}

void test_tiling() {
    const std::vector<Shape> shapes{{{2048, 2048, 1}}, {{128, 128, 256}}, {{1000, 37, 1}}, {{65535, 1, 1}},
                                    {{65536, 1, 1}},   {{255, 257, 1}},   {{41, 43, 47}},  {{1, 1, 1}}};
    for (const Shape& s : shapes) {
        for (std::size_t max_px : {kMaxTilePixels16, std::size_t{100}, std::size_t{1}}) {
            const auto tiles = make_tiles(s, max_px);
            std::vector<int> cover(s.count(), 0);
            for (const Box& b : tiles) {
                expect(b.shape.count() <= max_px && b.shape.count() > 0, "tile size within limit");
                for (int z = 0; z < b.shape.size[2]; ++z)
                    for (int y = 0; y < b.shape.size[1]; ++y)
                        for (int x = 0; x < b.shape.size[0]; ++x)
                            ++cover[(b.origin[0] + x) + s.size[0] * (static_cast<std::size_t>(b.origin[1] + y) +
                                                                     s.size[1] * static_cast<std::size_t>(b.origin[2] + z))];
            }
            bool exact = true;
            for (int c : cover) exact &= c == 1;
            expect(exact, "tiles cover the image exactly once");
        }
    }
    // The grid has the least cost (cuts across x weighted 2 in 3D) among all
    // grids that fit, against brute force, and the x cuts are on multiples of
    // x_align when there are at most ceil(nx / x_align) tiles along x.
    std::mt19937_64 rng(5);
    for (int trial = 0; trial < 400; ++trial) {
        std::uniform_int_distribution<int> ext(1, 40);
        const bool three = trial % 2 == 1;
        const Shape s{{ext(rng), ext(rng), three ? ext(rng) : 1}};
        const std::size_t max_px = std::uniform_int_distribution<std::size_t>(1, 400)(rng);
        const int align = std::uniform_int_distribution<int>(1, 8)(rng);
        const auto& n = s.size;
        auto cdiv = [](int a, int b) { return (a + b - 1) / b; };
        const int units = cdiv(n[0], align);
        auto x_bound = [&](int cx, int i) {  // the x cut rule, written out
            return cx <= units ? std::min(n[0], align * (i * units / cx)) : i * n[0] / cx;
        };
        const double wx = n[2] > 1 ? 2.0 : 1.0;
        auto cost = [&](int cx, int cy, int cz) {
            return wx * (cx - 1) * n[1] * n[2] + double(cy - 1) * n[0] * n[2] + double(cz - 1) * n[0] * n[1];
        };
        double best = -1;
        for (int cx = 1; cx <= n[0]; ++cx) {
            int widest = 0;
            for (int i = 0; i < cx; ++i) widest = std::max(widest, x_bound(cx, i + 1) - x_bound(cx, i));
            for (int cy = 1; cy <= n[1]; ++cy)
                for (int cz = 1; cz <= n[2]; ++cz)
                    if (std::size_t(widest) * cdiv(n[1], cy) * cdiv(n[2], cz) <= max_px &&
                        (best < 0 || cost(cx, cy, cz) < best))
                        best = cost(cx, cy, cz);
        }
        const auto tiles = make_tiles(s, max_px, align);
        std::array<int, 3> c{0, 0, 0};  // the grid: tiles with origin 0 on the other axes
        for (const Box& b : tiles)
            for (int d = 0; d < 3; ++d)
                if (b.origin[(d + 1) % 3] == 0 && b.origin[(d + 2) % 3] == 0) ++c[d];
        expect(std::size_t(c[0]) * c[1] * c[2] == tiles.size(), "tiles form a grid");
        expect(cost(c[0], c[1], c[2]) == best, "tile grid has the least cost");
        bool cuts = true;
        for (int i = 0; i < c[0]; ++i)
            for (const Box& b : tiles)
                if (b.origin[1] == 0 && b.origin[2] == 0 && b.origin[0] >= x_bound(c[0], i) &&
                    b.origin[0] < x_bound(c[0], i + 1))
                    cuts &= b.origin[0] == x_bound(c[0], i) && b.shape.size[0] == x_bound(c[0], i + 1) - x_bound(c[0], i);
        expect(cuts, "x cuts follow the alignment rule");
    }
    // 3D: cuts across x weighted, so tiles twice as long in x; of the grids
    // of equal cost, the one with the taller tiles in y (64x32x28 here, not
    // 64x25x36);
    // 2D: the least boundary with x cuts on multiples of 32 (8 x 9 tiles of
    // 256x227 here).
    for (const Box& b : make_tiles(Shape{{128, 128, 256}}))
        expect(b.shape.size[0] == 64 && b.shape.size[1] == 32 && b.shape.size[2] >= 28 && b.shape.size[2] <= 29,
               "3D tiles of 64x32x28");
    const auto t2 = make_tiles(Shape{{2048, 2048, 1}});
    expect(t2.size() == 72 && t2.front().shape.size[0] == 256 && t2.front().shape.size[1] == 227, "2D tiles of 256x227");
    for (const Box& b : make_tiles(Shape{{1000, 1000, 1}})) expect(b.origin[0] % 32 == 0, "x cuts on multiples of 32");
    expect(make_tiles(Shape{{65535, 1, 1}}).size() == 1, "65535 pixels fit in one 16-bit tile");
    expect(make_tiles(Shape{{65536, 1, 1}}).size() == 2, "65536 pixels need two 16-bit tiles");
}

template <class T>
void test_brute_force(Connectivity c, int levels, std::mt19937_64& rng) {
    std::uniform_int_distribution<int> extent(1, is_3d(c) ? 4 : 8);
    std::uniform_int_distribution<int> value(0, levels - 1);
    for (int iter = 0; iter < 300; ++iter) {
        const Shape s{{extent(rng), extent(rng), is_3d(c) ? extent(rng) : 1}};
        std::vector<T> f(s.count());
        for (auto& v : f) {
            const int x = value(rng);
            if constexpr (std::is_floating_point_v<T>)  // negative values, and both zeros
                v = x == 0 ? T(-0.0) : static_cast<T>(x - levels / 2) * T(0.37);
            else if constexpr (std::is_signed_v<T>)
                v = static_cast<T>(x - levels / 2);
            else
                v = static_cast<T>(x);
        }
        const std::span<const T> fs = f;
        for (const bool flood : {true, false}) {
            const auto t = flood ? compute_maxtree<T, std::uint16_t>(fs, s, c)
                                 : compute_maxtree_union_find<T, std::uint16_t>(fs, s, c);
            const std::string what = std::string(name(c)) + (flood ? " flooding" : " union-find");
            const std::string err = check_maxtree(fs, t);
            expect(err.empty(), what + " invariants: " + err);
            expect(matches_brute_force(fs, s, c, t), what + " matches brute force");
        }
    }
}

// Tiles cut from power-law noise, at the largest sizes the algorithms accept.
std::vector<std::uint16_t> noise_tile(const Shape& s, std::uint64_t seed) {
    Shape ns;
    for (int d = 0; d < 3; ++d) ns.size[d] = static_cast<int>(std::bit_ceil(static_cast<unsigned>(s.size[d])));
    const auto noise = quantize_u16(power_law_noise(ns, 2.0, seed));
    std::vector<std::uint16_t> f;
    detail::extract_tile(detail::pixel_view(noise.view()), Box{{0, 0, 0}, s}, f);
    return f;
}

constexpr Connectivity kAll[] = {Connectivity::C4, Connectivity::C8, Connectivity::C6, Connectivity::C26};

// Flooding and union-find give identical arrays (both build the injective
// max-tree of the order by (value, index), which is unique), also with many
// equal values; 16- and 32-bit indices agree too, also at the 16-bit limits.
void test_algorithms_agree() {
    for (Connectivity c : kAll) {
        const Shape s = is_3d(c) ? Shape{{32, 32, 63}} : Shape{{255, 257, 1}};  // 65535 pixels
        const auto f = noise_tile(s, 7);
        const std::span<const std::uint16_t> fs = f;
        const auto flood = compute_maxtree<std::uint16_t, std::uint16_t>(fs, s, c);
        const auto flood32 = compute_maxtree<std::uint16_t, std::uint32_t>(fs, s, c);
        // Also with many equal values (16 levels).
        std::vector<std::uint16_t> few(f.begin(), f.end());
        for (auto& v : few) v = static_cast<std::uint16_t>(v >> 12);
        for (const std::vector<std::uint16_t>* img : {&f, static_cast<const std::vector<std::uint16_t>*>(&few)}) {
            const std::span<const std::uint16_t> is = *img;
            const auto fi = compute_maxtree<std::uint16_t, std::uint16_t>(is, s, c);
            const auto ui = compute_maxtree_union_find<std::uint16_t, std::uint16_t>(is, s, c);
            expect(check_maxtree(is, fi).empty(), std::string(name(c)) + ": flooding invariants");
            expect(fi.parent == ui.parent && fi.order == ui.order,
                   std::string(name(c)) + ": flooding and union-find agree");
        }
        bool same = true;
        for (std::size_t i = 0; i < f.size(); ++i)
            same &= flood.parent[i] == flood32.parent[i] && flood.order[i] == flood32.order[i];
        expect(same, std::string(name(c)) + ": 16-bit and 32-bit indices agree");

        // Flooding needs no sentinel index, so a full 2^16-pixel tile fits 16 bits.
        const Shape full = is_3d(c) ? Shape{{64, 32, 32}} : Shape{{256, 256, 1}};
        const auto g = noise_tile(full, 8);
        const std::span<const std::uint16_t> gs = g;
        const auto t16 = compute_maxtree<std::uint16_t, std::uint16_t>(gs, full, c);
        const auto t32 = compute_maxtree_union_find<std::uint16_t, std::uint32_t>(gs, full, c);
        expect(check_maxtree(gs, t16).empty(), std::string(name(c)) + ": 65536-pixel tile invariants");
        same = true;
        for (std::size_t i = 0; i < g.size(); ++i) same &= t16.parent[i] == t32.parent[i] && t16.order[i] == t32.order[i];
        expect(same, std::string(name(c)) + ": 65536-pixel tile, 16-bit flooding = 32-bit union-find");
    }
    bool threw = false;
    try {
        std::vector<std::uint16_t> f(65537);
        (void)compute_maxtree<std::uint16_t, std::uint16_t>(f, Shape{{65537, 1, 1}}, Connectivity::C4);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    expect(threw, "65537-pixel tile is rejected with 16-bit indices");
    threw = false;
    try {
        std::vector<std::uint16_t> f(65536);
        (void)compute_maxtree_union_find<std::uint16_t, std::uint16_t>(f, Shape{{65536, 1, 1}}, Connectivity::C4);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    expect(threw, "union-find rejects a 65536-pixel tile with 16-bit indices");
}

// One workspace reused over tiles of varying shape gives the same trees as fresh ones.
void test_workspace_reuse(std::mt19937_64& rng) {
    MaxTreeWorkspace<std::uint16_t> ws;
    std::uniform_int_distribution<int> extent(1, 40), value(0, 9);
    for (int iter = 0; iter < 200; ++iter) {
        const Connectivity c = kAll[iter % 4];
        Shape s{{extent(rng), extent(rng), is_3d(c) ? extent(rng) : 1}};
        if (iter % 5 == 0) s = Shape{{16, 16, is_3d(c) ? 16 : 1}};  // repeat a shape: cached border
        std::vector<std::uint8_t> f(s.count());
        for (auto& v : f) v = static_cast<std::uint8_t>(value(rng));
        MaxTree<std::uint16_t> t;
        t.parent.resize(f.size());
        t.order.resize(f.size());
        compute_maxtree<std::uint8_t, std::uint16_t>(f, s, c, t.parent, t.order, ws);
        const auto fresh = compute_maxtree_union_find<std::uint8_t, std::uint16_t>(f, s, c);
        expect(t.parent == fresh.parent && t.order == fresh.order, "reused workspace gives the same tree");
    }
}

void test_rank_queue(std::mt19937_64& rng) {
    for (std::size_t cap : {std::size_t{1}, std::size_t{64}, std::size_t{65}, std::size_t{4096}, std::size_t{65536},
                            std::size_t{300000}}) {
        RankQueue q(cap);
        std::priority_queue<std::size_t> ref;
        std::vector<char> in(cap, 0);
        std::uniform_int_distribution<std::size_t> pick(0, cap - 1);
        bool ok = q.empty();
        for (int i = 0; i < 20000; ++i) {
            if (ref.empty() || rng() % 3 != 0) {
                const std::size_t r = pick(rng);
                if (in[r]) continue;
                in[r] = 1;
                q.insert(r);
                ref.push(r);
            } else {
                ok &= q.pop_max() == ref.top();
                in[ref.top()] = 0;
                ref.pop();
            }
            ok &= q.empty() == ref.empty();
        }
        while (!ref.empty()) {
            ok &= q.pop_max() == ref.top();
            ref.pop();
        }
        expect(ok && q.empty(), "RankQueue matches std::priority_queue, capacity " + std::to_string(cap));
    }
}

// The radix sort on sort_key against std::stable_sort, on values with every
// kind of float (negatives, both zeros, infinities, subnormals), at tile sizes
// and above 2^16 pixels.
template <class T>
void test_sort(std::mt19937_64& rng) {
    for (const std::size_t n : {std::size_t{1}, std::size_t{7}, std::size_t{1000}, std::size_t{70000}}) {
        std::vector<T> f(n);
        for (std::size_t i = 0; i < n; ++i) {
            const std::uint64_t r = rng();
            if constexpr (std::is_floating_point_v<T>) {
                constexpr T special[] = {T(0), T(-0.0), std::numeric_limits<T>::infinity(),
                                         -std::numeric_limits<T>::infinity(), std::numeric_limits<T>::denorm_min(),
                                         -std::numeric_limits<T>::denorm_min(), std::numeric_limits<T>::max(),
                                         std::numeric_limits<T>::lowest()};
                if (r % 8 == 0) f[i] = special[(r >> 8) % 8];
                else if (r % 8 == 1) f[i] = f[(r >> 8) % (i + 1)];  // ties
                else f[i] = static_cast<T>(std::ldexp(static_cast<double>(r >> 11) / 9007199254740992.0 - 0.5,
                                                      static_cast<int>((r >> 3) % 64) - 32));
            } else {
                f[i] = static_cast<T>(r % 5 == 0 ? r % 7 : r);
            }
        }
        std::vector<std::uint32_t> expected(n), order(n), rank(n), tmp(n);
        std::iota(expected.begin(), expected.end(), 0u);
        std::stable_sort(expected.begin(), expected.end(), [&](std::uint32_t a, std::uint32_t b) { return f[a] < f[b]; });
        const std::span<const T> fs = f;
        detail::sort_by_value<T, std::uint32_t>(fs, order, tmp);
        bool ranks_ok = true;
        std::vector<detail::SortItem<T, std::uint32_t>> a, b;
        detail::radix_sort_keys<T, std::uint32_t>(fs, tmp, rank.data(), a, b);
        for (std::size_t i = 0; i < n; ++i) ranks_ok &= rank[tmp[i]] == i;
        // -0 and +0 compare equal: stable_sort keeps them in index order, as must the radix sort.
        expect(order == expected && tmp == expected && ranks_ok,
               std::string("radix sort matches stable_sort, ") + typeid(T).name() + " n " + std::to_string(n));
    }
}

}  // namespace

int main() {
    std::mt19937_64 rng(12345);
    test_tiling();
    for (Connectivity c : {Connectivity::C4, Connectivity::C8, Connectivity::C6, Connectivity::C26}) {
        test_brute_force<std::uint8_t>(c, 3, rng);
        test_brute_force<std::uint8_t>(c, 256, rng);
        test_brute_force<std::uint16_t>(c, 4, rng);
        test_brute_force<std::uint16_t>(c, 65536, rng);
        test_brute_force<float>(c, 5, rng);
        test_brute_force<float>(c, 40, rng);
        test_brute_force<double>(c, 7, rng);
        test_brute_force<std::int16_t>(c, 9, rng);
        test_brute_force<std::uint32_t>(c, 6, rng);
    }
    test_sort<float>(rng);
    test_sort<double>(rng);
    test_sort<std::int8_t>(rng);
    test_sort<std::int32_t>(rng);
    test_sort<std::uint32_t>(rng);
    test_sort<std::uint64_t>(rng);
    test_algorithms_agree();
    test_workspace_reuse(rng);
    test_rank_queue(rng);
    if (failures) {
        std::cerr << failures << " failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "all tests passed\n";
    return EXIT_SUCCESS;
}
