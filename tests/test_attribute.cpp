// Tests: leaffix and rootfix (parallel) against leaffix_sequential and
// rootfix_sequential, on injective max-trees of 2D and 3D images (noise, few
// values, a ramp, a constant image) and on the forests left when such a
// max-tree is cut at a threshold (many roots).

#include <algorithm>
#include <bit>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <random>
#include <span>
#include <string>
#include <vector>

#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/leaffix.hpp"
#include "pmt/attribute/rootfix.hpp"
#include "pmt/common/connectivity.hpp"
#include "pmt/maxtree.hpp"
#include "pmt/tile/tile_maxtree.hpp"
#include "support/maxtree_union_find.hpp"
#include "support/noise.hpp"
#include "support/quick.hpp"
#include "support/sequential_scans.hpp"

using namespace pmt;

namespace {

int failures = 0;

void expect(bool cond, const std::string& what) {
    if (!cond) {
        ++failures;
        std::cerr << "FAIL: " << what << '\n';
    }
}

template <class Index>
struct Forest {
    std::vector<Index> parent;
    std::vector<Index> order;  // every node after its parent
};

// The images the trees come from: noise of all component sizes, few values
// (many equal values), a ramp (a chain through every pixel), a constant
// image (equal values linked in any order) and uniform noise (many leaves).
enum class ImageKind { PowerLaw, FewValues, Ramp, Constant, Uniform };

const char* name(ImageKind k) {
    switch (k) {
        case ImageKind::PowerLaw: return "power-law";
        case ImageKind::FewValues: return "few values";
        case ImageKind::Ramp: return "ramp";
        case ImageKind::Constant: return "constant";
        case ImageKind::Uniform: return "uniform";
    }
    return "?";
}

constexpr ImageKind kKinds[] = {ImageKind::PowerLaw, ImageKind::FewValues, ImageKind::Ramp, ImageKind::Constant,
                                ImageKind::Uniform};

std::vector<std::uint16_t> make_image(const Shape& s, ImageKind kind, std::uint64_t seed) {
    const std::size_t n = s.count();
    std::vector<std::uint16_t> f(n);
    if (kind == ImageKind::PowerLaw || kind == ImageKind::FewValues) {
        Shape ns;  // power_law_noise wants powers of two
        for (int d = 0; d < 3; ++d) ns.size[d] = static_cast<int>(std::bit_ceil(static_cast<unsigned>(s.size[d])));
        const auto noise = quantize_u16(power_law_noise(ns, 2.0, seed));
        for (int z = 0; z < s.size[2]; ++z)
            for (int y = 0; y < s.size[1]; ++y)
                for (int x = 0; x < s.size[0]; ++x) {
                    const std::uint16_t v = noise.data[noise.index(x, y, z)];
                    f[x + static_cast<std::size_t>(s.size[0]) * (y + static_cast<std::size_t>(s.size[1]) * z)] =
                        kind == ImageKind::FewValues ? static_cast<std::uint16_t>(v >> 14) : v;
                }
    } else if (kind == ImageKind::Ramp) {
        for (std::size_t i = 0; i < n; ++i) f[i] = static_cast<std::uint16_t>(i * 65535 / std::max<std::size_t>(n - 1, 1));
    } else if (kind == ImageKind::Uniform) {
        std::mt19937_64 rng(seed);
        for (auto& v : f) v = static_cast<std::uint16_t>(rng());
    }  // Constant: all zero
    return f;
}

// The nodes of a forest from the roots down: every node after its parent.
template <class Index>
std::vector<Index> top_down(const std::vector<Index>& parent) {
    const std::size_t n = parent.size();
    std::vector<std::size_t> start(n + 1, 0);
    for (std::size_t v = 0; v < n; ++v)
        if (parent[v] != v) ++start[parent[v] + 1];
    for (std::size_t v = 0; v < n; ++v) start[v + 1] += start[v];
    std::vector<Index> children(start[n]), order;
    std::vector<std::size_t> fill(start.begin(), start.end() - 1);
    for (std::size_t v = 0; v < n; ++v)
        if (parent[v] != v) children[fill[parent[v]]++] = static_cast<Index>(v);
    order.reserve(n);
    for (std::size_t v = 0; v < n; ++v)
        if (parent[v] == v) order.push_back(static_cast<Index>(v));
    for (std::size_t i = 0; i < order.size(); ++i)
        for (std::size_t j = start[order[i]]; j < start[order[i] + 1]; ++j) order.push_back(children[j]);
    return order;
}

// The forest left when every edge whose parent is below `cut` and whose
// child is not is removed: the lower part stays one tree, and every
// component at or above `cut` becomes a tree of its own (cut < 0: none).
template <class Index>
Forest<Index> cut_at(const std::vector<std::uint16_t>& f, std::vector<Index> parent, int cut) {
    if (cut >= 0)
        for (std::size_t v = 0; v < f.size(); ++v)
            if (f[parent[v]] < cut && f[v] >= cut) parent[v] = static_cast<Index>(v);
    Forest<Index> forest{std::move(parent), {}};
    forest.order = top_down(forest.parent);
    return forest;
}

// The injective max-tree of image f (the union-find reference: equal values
// by index), cut at `cut` (cut_at).
template <class Index>
Forest<Index> make_forest(const std::vector<std::uint16_t>& f, const Shape& s, Connectivity c, int cut = -1) {
    return cut_at<Index>(f, compute_maxtree_union_find<std::uint16_t, Index>(f, s, c).parent, cut);
}

std::uint64_t weight(std::uint64_t v) { return (v * 0x9e3779b97f4a7c15u) >> 40; }

struct Stats {
    std::uint64_t area = 0, sum = 0, max = 0;
    bool operator==(const Stats&) const = default;
};

// sort_edges: every node's edge, a root's self-loop included, sorted by
// parent, children in order.
template <class Index>
void check_edges(const Forest<Index>& f, std::span<const TreeEdge<Index>> edges, const std::string& what) {
    std::vector<TreeEdge<Index>> expected;
    for (std::size_t v = 0; v < f.parent.size(); ++v) expected.push_back({f.parent[v], static_cast<Index>(v)});
    std::stable_sort(expected.begin(), expected.end(),
                     [](const TreeEdge<Index>& x, const TreeEdge<Index>& y) { return x.a < y.a; });
    bool ok = edges.size() == expected.size();
    for (std::size_t i = 0; ok && i < edges.size(); ++i) ok = edges[i].a == expected[i].a && edges[i].b == expected[i].b;
    expect(ok, what + ": sort_edges");
}

// 2x2 matrices of integers modulo 2^64: an associative, non-commutative
// product, so rootfix must combine the path in root-to-node order.
struct Matrix {
    std::uint64_t a, b, c, d;
    bool operator==(const Matrix&) const = default;
};

Matrix operator*(const Matrix& x, const Matrix& y) {
    return {x.a * y.a + x.b * y.c, x.a * y.b + x.b * y.d, x.c * y.a + x.d * y.c, x.c * y.b + x.d * y.d};
}

// Rootfix: depth, maximum weight on the path, and the matrix product along
// the path.
template <class Index>
void check_rootfix(const Forest<Index>& f, std::span<const TreeEdge<Index>> edges, const std::string& what,
                   std::shared_ptr<const numa::Topology> topology) {
    const std::size_t n = f.parent.size();
    {
        const auto w = [](Index) { return std::uint32_t{1}; };
        const auto plus = [](std::uint32_t a, std::uint32_t b) { return a + b; };
        std::vector<std::uint32_t> expected(n), actual(n);
        rootfix_sequential<Index>(f.parent, f.order, std::span<std::uint32_t>(expected), w, plus);
        rootfix<Index>(edges, std::span<std::uint32_t>(actual), w, plus, topology);
        expect(actual == expected, what + ": rootfix depth");
    }
    {
        const auto w = [](Index v) { return weight(v); };
        const auto plus = [](std::uint64_t a, std::uint64_t b) { return std::max(a, b); };
        std::vector<std::uint64_t> expected(n), actual(n);
        rootfix_sequential<Index>(f.parent, f.order, std::span<std::uint64_t>(expected), w, plus);
        rootfix<Index>(edges, std::span<std::uint64_t>(actual), w, plus, topology);
        expect(actual == expected, what + ": rootfix max");
    }
    {
        const auto w = [](Index v) {
            const std::uint64_t h = weight(v);
            return Matrix{h | 1, h >> 3, h >> 7, (h >> 1) | 1};
        };
        const auto plus = [](const Matrix& a, const Matrix& b) { return a * b; };
        std::vector<Matrix> expected(n), actual(n);
        rootfix_sequential<Index>(f.parent, f.order, std::span<Matrix>(expected), w, plus);
        rootfix<Index>(edges, std::span<Matrix>(actual), w, plus, topology);
        expect(actual == expected, what + ": rootfix matrix product");
    }
}

// Area, sum and max of a per-node weight, in one attribute.
template <class Index>
void check(const Forest<Index>& f, const std::string& what,
           std::shared_ptr<const numa::Topology> topology = numa::Topology::system()) {
    const std::size_t n = f.parent.size();
    const Buffer<TreeEdge<Index>> sorted = sort_edges<Index>(f.parent, *topology);
    const std::span<const TreeEdge<Index>> edges(sorted.data(), sorted.size());
    check_edges(f, edges, what);
    const auto w = [](Index v) { return Stats{1, weight(v), weight(v)}; };
    const auto plus = [](Stats a, const Stats& b) {
        return Stats{a.area + b.area, a.sum + b.sum, std::max(a.max, b.max)};
    };
    std::vector<Stats> expected(n), actual(n);
    leaffix_sequential<Index>(f.parent, f.order, std::span<Stats>(expected), w, plus);
    leaffix<Index>(edges, std::span<Stats>(actual), w, plus, topology);
    expect(actual == expected, what + ": stats");

    std::vector<std::uint32_t> area(n);
    leaffix<Index>(edges, std::span<std::uint32_t>(area), [](Index) { return 1u; },
                   [](std::uint32_t a, std::uint32_t b) { return a + b; }, topology);
    bool ok = true;
    for (std::size_t v = 0; v < n; ++v) ok &= area[v] == expected[v].area;
    expect(ok, what + ": area");

    check_rootfix<Index>(f, edges, what, topology);
}

// Every image kind and connectivity, the max-tree and the forests cut at two
// thresholds, on `topology`. 3D shapes get a third extent.
template <class Index>
void test_images(const Shape& s2, const Shape& s3, std::shared_ptr<const numa::Topology> topology,
                 const std::string& tag) {
    for (const Connectivity c : {Connectivity::C4, Connectivity::C8, Connectivity::C6, Connectivity::C26}) {
        const Shape& s = is_3d(c) ? s3 : s2;
        for (const ImageKind kind : kKinds) {
            const auto f = make_image(s, kind, 7);
            for (const int cut : {-1, 1 << 14, 1 << 15}) {
                check(make_forest<Index>(f, s, c, cut),
                      tag + " " + name(kind) + " " + std::string(name(c)) + " " + std::to_string(s.size[0]) + "x" +
                          std::to_string(s.size[1]) + "x" + std::to_string(s.size[2]) +
                          (cut < 0 ? "" : ", cut at " + std::to_string(cut)),
                      topology);
            }
        }
    }
}

void test_small() {
    for (const Shape& s : {Shape{{1, 1, 1}}, Shape{{2, 1, 1}}, Shape{{3, 2, 1}}, Shape{{5, 7, 1}}, Shape{{17, 6, 1}},
                           Shape{{100, 1, 1}}})
        test_images<std::uint32_t>(s, Shape{{s.size[0], s.size[1], 3}}, numa::Topology::system(), "small");
}

void test_index_types() {
    test_images<std::uint16_t>(Shape{{250, 240, 1}}, Shape{{40, 40, 40}}, numa::Topology::system(), "uint16");
    test_images<std::uint64_t>(Shape{{400, 250, 1}}, Shape{{50, 40, 50}}, numa::Topology::system(), "uint64");
}

void test_large() {
    test_images<std::uint32_t>(Shape{{1024, 1024, 1}}, Shape{{128, 128, 64}}, numa::Topology::system(), "large");
    for (std::size_t nodes : {2, 3})
        test_images<std::uint32_t>(Shape{{600, 500, 1}}, Shape{{64, 64, 72}}, numa::Topology::virtual_nodes(nodes),
                                   std::to_string(nodes) + " virtual nodes");
}

void test_maxtrees() {
    // pmt::maxtree's tree (equal values in any order), and cut, on one and
    // several nodes.
    for (const Connectivity c : {Connectivity::C4, Connectivity::C8, Connectivity::C6, Connectivity::C26}) {
        const Shape s = is_3d(c) ? Shape{{32, 32, 64}} : Shape{{256, 256, 1}};
        for (const ImageKind kind : {ImageKind::PowerLaw, ImageKind::FewValues, ImageKind::Constant}) {
            Image<std::uint16_t> img(s);
            const auto f = make_image(s, kind, 3);
            std::copy(f.begin(), f.end(), img.data.begin());
            const auto tree = pmt::maxtree(img, c, 5);
            const std::vector<std::uint32_t> parent(tree.begin(), tree.end());
            for (const int cut : {-1, 1 << 15}) {
                const Forest<std::uint32_t> cf = cut_at<std::uint32_t>(f, parent, cut);
                for (std::size_t nodes : {1, 3})
                    check(cf,
                          "pmt::maxtree " + std::string(name(kind)) + " " + std::string(name(c)) +
                              (cut < 0 ? "" : ", cut") + ", " + std::to_string(nodes) + " node(s)",
                          nodes == 1 ? numa::Topology::system() : numa::Topology::virtual_nodes(nodes));
            }
        }
    }
}

// plus(a, b) always gets the part nearer the root as a: in leaffix a node's
// partial attribute and one of its descendants', in rootfix the path above
// and the part below. So on a max-tree, with the value as the attribute,
// min(a, b) == a (as the volume attribute's level). Checked on the union-find
// tree and on pmt::maxtree's (equal values linked in any order), whole and cut,
// on one and on several nodes.
void test_operand_order() {
    const auto img2d = quantize_u16(power_law_noise(pmt::Shape{{256, 256, 1}}, 2.0, 5));
    const auto img3d = quantize_u16(power_law_noise(pmt::Shape{{32, 32, 32}}, 2.0, 6));
    for (const Connectivity c : {Connectivity::C4, Connectivity::C8, Connectivity::C6, Connectivity::C26}) {
        const Image<std::uint16_t>& image = is_3d(c) ? img3d : img2d;
        for (const int levels : {65536, 4}) {  // noise, and many ties
            std::vector<std::uint16_t> f(image.data.begin(), image.data.end());
            if (levels == 4)
                for (auto& v : f) v = static_cast<std::uint16_t>(v >> 14);
            Image<std::uint16_t> img(image.shape);
            img.data = f;
            std::vector<std::vector<std::uint32_t>> trees;
            trees.push_back(compute_maxtree_union_find<std::uint16_t, std::uint32_t>(f, img.shape, c).parent);
            const auto whole = pmt::maxtree(img, c, 5);
            trees.emplace_back(whole.begin(), whole.end());
            for (std::size_t k = 0; k < 2; ++k) trees.push_back(cut_at<std::uint32_t>(f, trees[k], 1 << 15).parent);
            for (std::size_t nodes : {1, 3}) {
                const auto topology = nodes == 1 ? numa::Topology::system() : numa::Topology::virtual_nodes(nodes);
                for (std::size_t k = 0; k < trees.size(); ++k) {
                    const std::string what = "operand order " + std::string(name(c)) + " levels " +
                                             std::to_string(levels) + " tree " + std::to_string(k) + ", " +
                                             std::to_string(nodes) + " node(s)";
                    const Buffer<TreeEdge<std::uint32_t>> sorted = sort_edges<std::uint32_t>(trees[k], *topology);
                    const std::span<const TreeEdge<std::uint32_t>> edges(sorted.data(), sorted.size());
                    const auto value = [&](std::uint32_t v) { return f[v]; };
                    std::atomic<std::size_t> wrong{0};
                    std::vector<std::uint16_t> out(f.size());
                    leaffix<std::uint32_t>(
                        edges, std::span<std::uint16_t>(out), value,
                        [&](std::uint16_t a, std::uint16_t b) {
                            if (b < a) wrong.fetch_add(1, std::memory_order_relaxed);
                            return std::min(a, b);
                        },
                        topology);
                    expect(wrong == 0 && out == f, what + ": leaffix, min(a, b) == a");
                    wrong = 0;
                    rootfix<std::uint32_t>(
                        edges, std::span<std::uint16_t>(out), value,
                        [&](std::uint16_t a, std::uint16_t b) {
                            if (b < a) wrong.fetch_add(1, std::memory_order_relaxed);
                            return b;
                        },
                        topology);
                    expect(wrong == 0 && out == f, what + ": rootfix, min(a, b) == a");
                }
            }
        }
    }
}

// One ScanWorkspace for leaffix and rootfix calls on forests of changing size
// (large, small, larger, one node), on one and on several nodes.
void test_workspace() {
    for (std::size_t nodes : {1, 3}) {
        const auto topology = nodes == 1 ? numa::Topology::system() : numa::Topology::virtual_nodes(nodes);
        ScanWorkspace<std::uint32_t> ws;
        std::uint64_t seed = 11;
        for (const Shape& shape : {Shape{{500, 400, 1}}, Shape{{17, 1, 1}}, Shape{{1, 1, 1}}, Shape{{600, 500, 1}},
                                   Shape{{40, 25, 1}}, Shape{{500, 500, 1}}}) {
            for (const ImageKind kind : {ImageKind::PowerLaw, ImageKind::Ramp, ImageKind::Uniform}) {
                const Forest<std::uint32_t> f =
                    make_forest<std::uint32_t>(make_image(shape, kind, seed++), shape, Connectivity::C4, 1 << 15);
                const std::size_t n = f.parent.size();
                const std::string what = "workspace (" + std::to_string(nodes) + " node(s)) " + name(kind) +
                                         " n=" + std::to_string(n);
                const Buffer<TreeEdge<std::uint32_t>> sorted = sort_edges<std::uint32_t>(f.parent, *topology);
                const std::span<const TreeEdge<std::uint32_t>> edges(sorted.data(), sorted.size());
                const auto one = [](std::uint32_t) { return std::uint64_t{1}; };
                const auto add = [](std::uint64_t a, std::uint64_t b) { return a + b; };
                std::vector<std::uint64_t> expected(n), actual(n);
                leaffix_sequential<std::uint32_t>(f.parent, f.order, std::span<std::uint64_t>(expected), one, add);
                leaffix<std::uint32_t>(edges, std::span<std::uint64_t>(actual), one, add, topology, &ws);
                expect(actual == expected, what + ": area");
                rootfix_sequential<std::uint32_t>(f.parent, f.order, std::span<std::uint64_t>(expected), one, add);
                rootfix<std::uint32_t>(edges, std::span<std::uint64_t>(actual), one, add, topology, &ws);
                expect(actual == expected, what + ": depth");
            }
        }
    }
}

}  // namespace

int main(int argc, char** argv) {
    pmt::testing::parse_args(argc, argv);
    test_small();
    test_index_types();
    if (!pmt::testing::quick) test_large();
    test_maxtrees();
    test_operand_order();
    test_workspace();
    if (failures) {
        std::cerr << failures << " failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "all leaffix and rootfix tests passed\n";
    return EXIT_SUCCESS;
}
