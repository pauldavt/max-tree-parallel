// Tests: subtractive_filter, direct_filter and direct_filter_increasing
// (rootfix_direct and rootfix_direct_increasing; criterion
// area >= lambda, the root always kept) against brute-force threshold
// decompositions,
// on image_maxtree's injective tree (several tiles and parts, 2D and 3D, one and
// several virtual NUMA nodes, equal values in any order) and on the
// union-find reference's (equal values by index).

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/leaffix.hpp"
#include "pmt/attribute/rootfix.hpp"
#include "pmt/attribute/rootfix_direct.hpp"
#include "pmt/common/connectivity.hpp"
#include "pmt/common/image.hpp"
#include "pmt/filter/direct.hpp"
#include "pmt/filter/subtractive.hpp"
#include "pmt/part_trees/part_maxtrees.hpp"
#include "pmt/partition/partition.hpp"
#include "pmt/tile/tile_maxtrees.hpp"
#include "pmt/tile/tiling.hpp"
#include "support/maxtree_union_find.hpp"
#include "support/quick.hpp"

using namespace pmt;

namespace {

int failures = 0;

void expect(bool cond, const std::string& what) {
    if (!cond) {
        ++failures;
        std::cerr << "FAIL: " << what << '\n';
    }
}

// Calls component(level index, pixels) for every connected component of
// {f >= levels[l]}, for every grey level of the image, lowest first.
template <class T, class Component>
void for_level_components(const Image<T>& img, Connectivity c, const std::vector<T>& levels, Component&& component) {
    const std::size_t n = img.data.size();
    std::vector<std::size_t> seen(n, 0);  // last level + 1 at which a pixel was reached
    std::vector<std::size_t> comp, stack;
    const auto& s = img.shape.size;
    for (std::size_t l = 0; l < levels.size(); ++l) {
        const T hi = levels[l];
        for (std::size_t start = 0; start < n; ++start) {
            if (img.data[start] < hi || seen[start] == l + 1) continue;
            comp.clear();
            stack.assign(1, start);
            seen[start] = l + 1;
            while (!stack.empty()) {
                const std::size_t p = stack.back();
                stack.pop_back();
                comp.push_back(p);
                const int x = static_cast<int>(p % s[0]), y = static_cast<int>(p / s[0] % s[1]),
                          z = static_cast<int>(p / s[0] / s[1]);
                for (const Offset& o : neighbor_offsets(c)) {
                    const int nx = x + o.dx, ny = y + o.dy, nz = z + o.dz;
                    if (nx < 0 || ny < 0 || nz < 0 || nx >= s[0] || ny >= s[1] || nz >= s[2]) continue;
                    const std::size_t q = img.index(nx, ny, nz);
                    if (img.data[q] >= hi && seen[q] != l + 1) {
                        seen[q] = l + 1;
                        stack.push_back(q);
                    }
                }
            }
            component(l, comp);
        }
    }
}

template <class T>
std::vector<T> grey_levels(const Image<T>& img) {
    std::vector<T> levels(img.data.begin(), img.data.end());
    std::sort(levels.begin(), levels.end());
    levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
    return levels;
}

// Subtractive, by definition, level by level: for each pair of consecutive
// grey levels lo < hi of the image, a pixel x with f(x) >= hi loses hi - lo
// when its connected component of {f >= hi} has fewer than lambda pixels.
template <class T>
std::vector<T> brute_force(const Image<T>& img, Connectivity c, std::uint64_t lambda) {
    const std::vector<T> levels = grey_levels(img);
    std::vector<T> out(img.data.begin(), img.data.end());
    for_level_components(img, c, levels, [&](std::size_t l, const std::vector<std::size_t>& comp) {
        if (l == 0 || comp.size() >= lambda) return;
        const T drop = static_cast<T>(levels[l] - levels[l - 1]);
        for (std::size_t p : comp) out[p] = static_cast<T>(out[p] - drop);
    });
    return out;
}

// Direct (area opening), by definition: the highest grey level h at which
// x's component of {f >= h} has at least lambda pixels, else the minimum.
template <class T>
std::vector<T> brute_force_direct(const Image<T>& img, Connectivity c, std::uint64_t lambda) {
    const std::vector<T> levels = grey_levels(img);
    std::vector<T> out(img.data.size(), levels.front());
    for_level_components(img, c, levels, [&](std::size_t l, const std::vector<std::size_t>& comp) {
        if (comp.size() >= lambda)
            for (std::size_t p : comp) out[p] = levels[l];  // levels in increasing order
    });
    return out;
}

enum class Rule { Subtractive, Direct, DirectIncreasing };

template <class T, class Index>
void apply(Rule rule, std::span<const T> f, std::span<const Index> parent, std::uint64_t lambda, std::span<T> out,
           const std::shared_ptr<const numa::Topology>& topology) {
    const std::size_t n = f.size();
    const auto sorted = sort_edges<Index>(parent, *topology);
    const std::span<const TreeEdge<Index>> edges(sorted.data(), sorted.size());
    std::vector<Index> area(n);
    leaffix<Index>(
        edges, std::span<Index>(area), [](Index) { return Index{1}; },
        [](Index a, Index b) { return static_cast<Index>(a + b); }, topology);
    const std::uint64_t lam = std::min<std::uint64_t>(lambda, n);  // the root (area n) is always kept
    if (rule == Rule::Subtractive)
        subtractive_filter<T, Index>(f, parent, edges, [&](Index v) { return area[v] >= lambda; }, out, topology);
    else if (rule == Rule::Direct)
        direct_filter<T, Index>(f, edges, [&](Index v) { return area[v] >= lam; }, out, topology);
    else
        direct_filter_increasing<T, Index>(f, edges, [&](Index v) { return area[v] >= lam; }, out, topology);
}

template <class T, class Index = std::uint32_t>
std::vector<T> filter_image_tree(const Image<T>& img, Connectivity c, std::size_t max_tile, unsigned k,
                             std::uint64_t lambda, const std::shared_ptr<const numa::Topology>& topology,
                             Rule rule = Rule::Subtractive) {
    const auto tiles = make_tiles(img.shape, max_tile);
    const auto trees = compute_tile_maxtrees(img.view(), tiles, c, *topology);
    PartitionedGraph<pixel_code_t<T>, Index> pg;
    PartWorkspace<Index> ws;
    image_maxtree(img.view(), trees, c, k, pg, ws, *topology);
    std::vector<T> out(img.data.size());
    apply<T, Index>(rule, img.data, std::span<const Index>(pg.parent.data(), pg.parent.size()), lambda, out,
                    topology);
    return out;
}

template <class T>
Image<T> random_image(const Shape& s, int levels, std::mt19937_64& rng) {
    Image<T> img(s);
    std::uniform_int_distribution<int> v(0, levels - 1);
    for (auto& x : img.data) x = static_cast<T>(v(rng));
    return img;
}

template <class T>
void check(const Image<T>& img, Connectivity c, std::size_t max_tile, unsigned k, std::uint64_t lambda,
           const std::shared_ptr<const numa::Topology>& topology, const std::string& what) {
    const auto reference = compute_maxtree_union_find<T, std::uint32_t>(img.data, img.shape, c);
    const std::span<const std::uint32_t> reference_parent(reference.parent.data(), reference.parent.size());
    for (Rule rule : {Rule::Subtractive, Rule::Direct, Rule::DirectIncreasing}) {
        const std::string name = what + (rule == Rule::Subtractive ? ", subtractive"
                                         : rule == Rule::Direct    ? ", direct"
                                                                   : ", direct increasing");
        const auto expected =
            rule == Rule::Subtractive ? brute_force(img, c, lambda) : brute_force_direct(img, c, lambda);
        expect(filter_image_tree(img, c, max_tile, k, lambda, topology, rule) == expected,
               name + ": whole-image injective tree");
        std::vector<T> out(img.data.size());
        apply<T, std::uint32_t>(rule, img.data, reference_parent, lambda, out, topology);
        expect(out == expected, name + ": union-find tree");
    }
}

template <class T>
void test_random(std::mt19937_64& rng, const std::shared_ptr<const numa::Topology>& topology,
                 const std::string& tag) {
    std::uniform_int_distribution<int> e2(1, 40), e3(1, 10), tile(4, 80), parts(1, 6), lev(2, 40);
    std::uniform_int_distribution<std::uint64_t> lam(1, 60);
    for (int i = 0; i < 40; ++i) {
        const bool three = i % 4 == 3;
        const Shape s = three ? Shape{{e3(rng), e3(rng), e3(rng)}} : Shape{{e2(rng), e2(rng), 1}};
        const auto img = random_image<T>(s, lev(rng), rng);
        const Connectivity c = three ? (i % 8 == 3 ? Connectivity::C6 : Connectivity::C26)
                                     : (i % 2 ? Connectivity::C8 : Connectivity::C4);
        const auto lambda = lam(rng);
        const std::string what = tag + " " + std::to_string(sizeof(T) * 8) + "-bit image " + std::to_string(i) +
                                 " (" + std::to_string(s.size[0]) + "x" + std::to_string(s.size[1]) + "x" +
                                 std::to_string(s.size[2]) + ", lambda " + std::to_string(lambda) + ")";
        check(img, c, static_cast<std::size_t>(tile(rng)), static_cast<unsigned>(parts(rng)), lambda, topology,
              what);
    }
}

void test_edge_cases(const std::shared_ptr<const numa::Topology>& topology) {
    std::mt19937_64 rng(7);
    const auto img = random_image<std::uint8_t>(Shape{{37, 23, 1}}, 256, rng);
    const std::uint8_t lo = *std::min_element(img.data.begin(), img.data.end());
    Image<std::uint8_t> one(Shape{{1, 1, 1}});
    one.data[0] = 9;
    Image<std::uint16_t> constant(Shape{{50, 30, 1}});
    std::fill(constant.data.begin(), constant.data.end(), std::uint16_t{1234});
    const auto img16 = random_image<std::uint16_t>(Shape{{41, 29, 1}}, 30, rng);
    for (Rule rule : {Rule::Subtractive, Rule::Direct, Rule::DirectIncreasing}) {
        const std::string tag = rule == Rule::Subtractive ? "subtractive: "
                                : rule == Rule::Direct    ? "direct: "
                                                          : "direct increasing: ";
        const auto expected = [&](const auto& image, Connectivity c, std::uint64_t lambda) {
            return rule == Rule::Subtractive ? brute_force(image, c, lambda) : brute_force_direct(image, c, lambda);
        };
        // lambda = 1: no node has area below 1, so the image is unchanged.
        expect(filter_image_tree(img, Connectivity::C4, 100, 4, 1, topology, rule) == img.data,
               tag + "lambda 1 is the identity");
        // lambda above the image size: everything flattens to the minimum
        // (the direct rules keep the root).
        const auto flat = filter_image_tree(img, Connectivity::C8, 100, 4, img.data.size() + 1, topology, rule);
        expect(std::all_of(flat.begin(), flat.end(), [&](std::uint8_t v) { return v == lo; }),
               tag + "lambda above the size flattens to the minimum");
        expect(filter_image_tree(img, Connectivity::C8, 100, 4, img.data.size(), topology, rule) ==
                   expected(img, Connectivity::C8, img.data.size()),
               tag + "lambda equal to the size");
        // A single pixel and a constant image.
        expect(filter_image_tree(one, Connectivity::C4, 100, 1, 5, topology, rule) == one.data, tag + "single pixel");
        expect(filter_image_tree(constant, Connectivity::C4, 200, 3, 10, topology, rule) == constant.data,
               tag + "constant image");
        // 64-bit indices give the same result.
        expect((filter_image_tree<std::uint16_t, std::uint64_t>(img16, Connectivity::C8, 150, 3, 12, topology, rule) ==
                expected(img16, Connectivity::C8, 12)),
               tag + "64-bit indices");
    }
    // Larger noise image: deep removed subtrees, several contraction rounds.
    const auto big = random_image<std::uint16_t>(Shape{{200, 150, 1}}, 1000, rng);
    for (std::uint64_t lambda : {2u, 50u, 3000u, 29999u, 40000u}) {
        const auto expected = brute_force_direct(big, Connectivity::C4, lambda);
        expect(filter_image_tree(big, Connectivity::C4, 4000, 5, lambda, topology, Rule::Direct) == expected,
               "direct: 200x150 noise, lambda " + std::to_string(lambda));
        expect(filter_image_tree(big, Connectivity::C4, 4000, 5, lambda, topology, Rule::DirectIncreasing) == expected,
               "direct increasing: 200x150 noise, lambda " + std::to_string(lambda));
    }
    // direct_filter on small trees.
    {
        const std::vector<std::uint32_t> parent = {0, 0, 1};  // a chain 0 <- 1 <- 2
        const auto sorted = sort_edges<std::uint32_t>(parent, *topology);
        const std::span<const TreeEdge<std::uint32_t>> edges(sorted.data(), sorted.size());
        const std::vector<int> f = {10, 11, 12};
        std::vector<int> out(3);
        const auto run = [&](auto m) {
            direct_filter<int, std::uint32_t>(std::span<const int>(f), edges, m, std::span<int>(out), topology);
            return out;
        };
        expect(run([](std::uint32_t v) { return v == 0; }) == std::vector<int>({10, 10, 10}),
               "direct_filter: only the root kept");
        expect(run([](std::uint32_t v) { return v < 2; }) == std::vector<int>({10, 11, 11}), "direct_filter: a chain");
        constexpr int lowest = std::numeric_limits<int>::lowest();
        expect(run([](std::uint32_t) { return false; }) == std::vector<int>({lowest, lowest, lowest}),
               "direct_filter: nothing kept gives the lowest value");
    }
    {
        // A forest: 0 <- 1 and 2 <- 3 <- 4. Kept: 0, 1 and the root 2.
        const std::vector<std::uint32_t> parent = {0, 0, 2, 2, 3};
        const auto sorted = sort_edges<std::uint32_t>(parent, *topology);
        const std::span<const TreeEdge<std::uint32_t>> edges(sorted.data(), sorted.size());
        const std::vector<int> f = {10, 11, 12, 13, 14};
        std::vector<int> out(5);
        direct_filter<int, std::uint32_t>(
            std::span<const int>(f), edges, [](std::uint32_t v) { return v <= 2; }, std::span<int>(out), topology);
        expect(out == std::vector<int>({10, 11, 12, 12, 12}), "direct_filter: a forest, a tree with only its root kept");
        rootfix_direct_increasing<int, std::uint32_t>(
            std::span<const int>(f), edges, [](std::uint32_t v) { return v <= 2; }, std::span<int>(out), topology);
        expect(out == std::vector<int>({10, 11, 12, 12, 12}), "rootfix_direct_increasing: a forest");
        rootfix_direct_increasing<int, std::uint32_t>(
            std::span<const int>(f), edges, [](std::uint32_t) { return false; }, std::span<int>(out), topology);
        expect(out == std::vector<int>(5, std::numeric_limits<int>::lowest()), "rootfix_direct_increasing: nothing kept");
    }
    {
        // A non-increasing criterion on a noise tree: rootfix_direct equals
        // the generic rootfix with the same w and max.
        std::mt19937_64 r2(11);
        const auto noise = random_image<std::uint16_t>(Shape{{300, 200, 1}}, 500, r2);
        const auto tree = compute_maxtree_union_find<std::uint16_t, std::uint32_t>(noise.data, noise.shape,
                                                                                    Connectivity::C4);
        const auto sorted = sort_edges<std::uint32_t>(std::span<const std::uint32_t>(tree.parent.data(),
                                                                                     tree.parent.size()),
                                                      *topology);
        const std::span<const TreeEdge<std::uint32_t>> edges(sorted.data(), sorted.size());
        const std::span<const std::uint16_t> f(noise.data);
        const auto m = [&](std::uint32_t v) { return tree.parent[v] == v || (v * 2654435761u) % 7 < 2; };
        std::vector<std::uint16_t> a(f.size()), b(f.size());
        rootfix<std::uint32_t>(
            edges, std::span(a), [&](std::uint32_t v) { return m(v) ? f[v] : std::uint16_t{0}; },
            [](std::uint16_t x, std::uint16_t y) { return std::max(x, y); }, topology);
        rootfix_direct<std::uint16_t, std::uint32_t>(f, edges, m, std::span(b), topology);
        expect(a == b, "rootfix_direct: a non-increasing criterion, as rootfix");
    }
}

}  // namespace

int main(int argc, char** argv) {
    pmt::testing::parse_args(argc, argv);
    std::mt19937_64 rng(2026);
    for (std::size_t nodes : {1, 3}) {
        if (pmt::testing::quick && nodes != 1) continue;
        const auto topology = nodes == 1 ? numa::Topology::system() : numa::Topology::virtual_nodes(nodes);
        const std::string tag = std::to_string(nodes) + " node(s)";
        test_random<std::uint8_t>(rng, topology, tag);
        if (!pmt::testing::quick) test_random<std::uint16_t>(rng, topology, tag);
        test_random<float>(rng, topology, tag);  // small integer values: exact sums
        test_edge_cases(topology);
    }
    if (failures) {
        std::cerr << failures << " failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "all filter tests passed\n";
    return EXIT_SUCCESS;
}
