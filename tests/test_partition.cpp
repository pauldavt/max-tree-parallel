// Tests partition_graph against its definition, and the part max-trees
// (part_trees/part_maxtrees.hpp)
// against the max-tree of the whole image.
//
// G' is the graph made of the tile max-tree edges and of all pairs of
// neighbouring pixels in different tiles; its max-tree is that of the image.
// H is the graph made of the parent links partition_graph fixed and of the
// edges of all parts. Partitioning must keep the max-tree: the pixel trees
// (strict order by (value, index)) of H and G' must be equal, every fixed
// link must be a parent in that tree, and every edge must lie within its part.
// The part max-trees must give a max-tree equal to that pixel tree up to the choice of
// pixels among equal values (node_tree): a tree, every pixel's parent of lower
// or equal value, with the same nodes and node parents, and no pixel with more
// children than neighbours (the injective max-tree of some order).

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <span>
#include <string>
#include <typeinfo>
#include <type_traits>
#include <utility>
#include <vector>

#include "pmt/common/connectivity.hpp"
#include "pmt/tile/tile_maxtree.hpp"
#include "pmt/part_trees/part_maxtrees.hpp"
#include "pmt/partition/partition.hpp"
#include "pmt/parallel/numa.hpp"
#include "pmt/tile/tile_maxtrees.hpp"
#include "pmt/tile/tiling.hpp"
#include "support/maxtree_union_find.hpp"
#include "support/noise.hpp"
#include "support/quick.hpp"
#include "support/verify.hpp"

using namespace pmt;

namespace {

int failures = 0;

// The machine's nodes, or 2 or 3 virtual ones (groups of the pool's threads,
// without hardware binding), so that the multi-node paths run on any machine.
const numa::Topology& topology_for(int i) {
    static const auto system = numa::Topology::system();
    static const auto two = numa::Topology::virtual_nodes(2), three = numa::Topology::virtual_nodes(3);
    return i % 3 == 0 ? *system : i % 3 == 1 ? *two : *three;
}

void expect(bool cond, const std::string& what) {
    if (!cond) {
        ++failures;
        std::cerr << "FAIL: " << what << '\n';
    }
}

using Pairs = std::vector<std::pair<std::uint32_t, std::uint32_t>>;

template <class T>
std::vector<std::uint32_t> key_order(const std::vector<T>& v) {
    std::vector<std::uint32_t> order(v.size());
    std::iota(order.begin(), order.end(), 0u);
    std::stable_sort(order.begin(), order.end(), [&](std::uint32_t a, std::uint32_t b) { return v[a] < v[b]; });
    return order;
}

// Pixel tree of the graph (values v, edges): union-find in decreasing key
// order, so each pixel's parent has a lower key (the injective max-tree of
// the order by (value, index)).
template <class T>
std::vector<std::uint32_t> pixel_tree(const std::vector<T>& v, const Pairs& edges) {
    const std::size_t n = v.size();
    std::vector<std::uint32_t> start(n + 1, 0), adj(2 * edges.size());
    for (auto [a, b] : edges) ++start[a + 1], ++start[b + 1];
    for (std::size_t i = 0; i < n; ++i) start[i + 1] += start[i];
    std::vector<std::uint32_t> fill(start.begin(), start.end() - 1);
    for (auto [a, b] : edges) adj[fill[a]++] = b, adj[fill[b]++] = a;

    const auto order = key_order(v);
    std::vector<std::uint32_t> parent(n), zpar(n, UINT32_MAX);
    auto find = [&](std::uint32_t x) {
        while (zpar[x] != x) x = zpar[x] = zpar[zpar[x]];
        return x;
    };
    for (std::size_t i = n; i-- > 0;) {
        const std::uint32_t p = order[i];
        parent[p] = zpar[p] = p;
        for (std::uint32_t j = start[p]; j < start[p + 1]; ++j) {
            const std::uint32_t q = adj[j];
            if (zpar[q] == UINT32_MAX) continue;
            const std::uint32_t r = find(q);
            if (r != p) parent[r] = zpar[r] = p;
        }
    }
    return parent;
}

// Pixel indices as 32-bit ones (the test images are small).
template <class Index>
std::vector<std::uint32_t> to_u32(std::span<const Index> x) {
    std::vector<std::uint32_t> y(x.size());
    std::transform(x.begin(), x.end(), y.begin(), [](Index i) { return static_cast<std::uint32_t>(i); });
    return y;
}

// Index: the index type of partition_graph and the part max-trees.
template <class Index = std::uint32_t, class T>
void check_partition(const Image<T>& img, Connectivity c, std::size_t max_tile, unsigned k,
                     const numa::Topology& topology,
                     const std::string& what_, QuantileMethod method = QuantileMethod::Sample) {
    const char* method_names[] = {"sample", "histogram"};
    const std::string what = what_ + " " + method_names[static_cast<int>(method)] +
                             " index " +
                             std::to_string(8 * sizeof(Index));
    const auto tiles = make_tiles(img.shape, max_tile);
    const auto trees = compute_tile_maxtrees(img.view(), tiles, c, topology);
    PartitionedGraph<pixel_code_t<T>, Index> pg;
    if (method == QuantileMethod::Sample)
        partition_graph<QuantileMethod::Sample>(img.view(), trees, c, k, pg, topology);
    else
        partition_graph(img.view(), trees, c, k, pg, topology);
    const std::size_t n = img.data.size();


    // G': tile trees plus all neighbour pairs across tiles.
    std::vector<std::uint32_t> tile_of(n);
    Pairs g1;
    for (std::size_t t = 0; t < trees.size(); ++t) {
        const auto& tr = trees[t];
        std::vector<std::uint32_t> off;
        detail::tile_to_image_offsets(tr.box.shape, static_cast<std::uint32_t>(img.shape.size[0]),
                                      static_cast<std::uint32_t>(img.shape.size[1]), off);
        const auto base = static_cast<std::uint32_t>(img.index(tr.box.origin[0], tr.box.origin[1], tr.box.origin[2]));
        for (std::size_t p = 0; p < off.size(); ++p) {
            tile_of[base + off[p]] = static_cast<std::uint32_t>(t);
            if (tr.tree.parent[p] != p) g1.emplace_back(base + off[tr.tree.parent[p]], base + off[p]);
        }
    }
    const auto& s = img.shape.size;
    for (int z = 0; z < s[2]; ++z)
        for (int y = 0; y < s[1]; ++y)
            for (int x = 0; x < s[0]; ++x)
                for (const Offset& o : neighbor_offsets(c)) {
                    const int nx = x + o.dx, ny = y + o.dy, nz = z + o.dz;
                    if (nx < 0 || ny < 0 || nz < 0 || nx >= s[0] || ny >= s[1] || nz >= s[2]) continue;
                    const auto p = static_cast<std::uint32_t>(img.index(x, y, z));
                    const auto q = static_cast<std::uint32_t>(img.index(nx, ny, nz));
                    if (q < p && tile_of[p] != tile_of[q]) g1.emplace_back(q, p);
                }
    const auto t1 = pixel_tree(img.data, g1);

    // The tile trees and cross-tile pairs describe the image's max-tree.
    const auto whole = compute_maxtree_union_find<T, std::uint32_t>(img.data, img.shape, c);
    expect(t1 == whole.parent, what + ": G' has the image's max-tree");

    // H: fixed links plus the edges of all parts.
    Pairs h;
    bool links_ok = true;
    for (std::uint32_t x = 0; x < n; ++x)
        if (pg.parent[x] != x) {
            h.emplace_back(static_cast<std::uint32_t>(pg.parent[x]), x);
            links_ok &= pg.parent[x] == t1[x];
        }
    expect(links_ok, what + ": every fixed link is a parent of the max-tree");

    const detail::KeyLess<const T*> less{img.data.data()};
    const auto code = detail::pixel_view(img.view());  // the values in pg
    auto part_of = [&](Index x) {
        unsigned p = 0;
        const auto kx = detail::sort_key(img.data[x]);
        while (p + 1 < k && (pg.bound_key[p] < kx || (pg.bound_key[p] == kx && pg.bound_index[p] <= x)))
            ++p;
        return p;
    };
    // Balance, whatever the values: the bounds are quantiles of the lower
    // endpoints of the tile graphs' edges, over keys (value, index) that
    // differ for every node, so each part has its share of those edges, give
    // or take the histogram's tolerance (2% of a part) and one node's edges.
    // The sampling methods are exact too when they take every edge, else
    // within sampling error.
    if (k > 1) {
        std::vector<std::size_t> per_part(k, 0), per_node(n, 0);
        std::size_t total = 0;
        for (const auto& g : pg.tiles)
            for (const auto& e : g.edges) {
                ++per_part[part_of(e.a)];
                ++per_node[e.a];
                ++total;
            }
        const std::size_t slack = total / k / 50 + *std::max_element(per_node.begin(), per_node.end());
        const std::size_t largest = *std::max_element(per_part.begin(), per_part.end());
        const std::size_t samples =
            method == QuantileMethod::Sample ? detail::sample_count(k, pg.sample_factor) : total;
        const std::size_t share = samples >= total ? total / k + 1 : total / k + total / k / 4;
        expect(largest <= share + 2 * slack,
               what + ": balanced parts (largest " + std::to_string(largest) + " of " + std::to_string(total) +
                   " edges, slack " + std::to_string(slack) + ")");
    }
    bool within = pg.offsets.size() == k + 1 && pg.offsets[k] == pg.edges.size() &&
                  pg.edge_values.size() == pg.edges.size() && pg.node_offsets.size() == k + 1 &&
                  pg.node_offsets[k] == pg.nodes.size() && pg.node_parent.size() == pg.nodes.size();
    bool nodes_ok = within;
    for (unsigned p = 0; p < k && within; ++p) {
        const Index* nodes = pg.nodes.data() + pg.node_offsets[p];
        const std::size_t m = pg.node_offsets[p + 1] - pg.node_offsets[p];
        for (std::size_t i = 0; i < m; ++i) {
            const Index x = nodes[i], q = pg.node_parent[pg.node_offsets[p] + i];
            nodes_ok &= part_of(x) == p &&
                        (pg.parent[x] == x ? q == i : q == PartitionedGraph<pixel_code_t<T>, Index>::kFixed);
        }
        for (std::size_t i = pg.offsets[p]; i < pg.offsets[p + 1]; ++i) {
            const auto e = pg.edges[i];
            within &= e.a < m && e.b < m;
            if (!within) break;
            const auto a = static_cast<std::uint32_t>(nodes[e.a]), b = static_cast<std::uint32_t>(nodes[e.b]);
            within &= less(a, b) && part_of(a) == p && part_of(b) == p && pg.edge_values[i] == code[a];
            h.emplace_back(a, b);
        }
    }
    expect(within, what + ": every edge lies within its part, lower endpoint first");
    expect(nodes_ok, what + ": nodes of the parts");
    expect(pixel_tree(img.data, h) == t1, what + ": partitioned graph keeps the max-tree");

    // Part max-trees: a max-tree of G', so of the image.
    const auto expected = node_tree<T>(img.data, t1);
    PartWorkspace<Index> ws;
    part_maxtrees(img.view(), pg, ws, topology);
    const auto image_tree = node_tree<T>(img.data, to_u32<Index>(pg.parent));
    expect(!image_tree.empty() && image_tree == expected, what + ": part max-trees");
    // The result is the injective max-tree of some order: no pixel has more children than a pixel has neighbours.
    const auto max_children = [n](std::span<const Index> parent) {
        std::vector<std::size_t> children(n, 0);
        for (std::size_t x = 0; x < n; ++x)
            if (parent[x] != x) ++children[parent[x]];
        return n == 0 ? std::size_t{0} : *std::max_element(children.begin(), children.end());
    };
    const std::size_t neighbours = neighbor_offsets(c).size();
    expect(max_children(pg.parent) <= neighbours, what + ": part max-trees' in-degree");
    PartitionedGraph<pixel_code_t<T>, Index> pg2;
    image_maxtree(img.view(), trees, c, k, pg2, ws, topology);
    expect(node_tree<T>(img.data, to_u32<Index>(pg2.parent)) == expected, what + ": image_maxtree");
    expect(max_children(pg2.parent) <= neighbours, what + ": image_maxtree's in-degree");
    // node_tree on 64-bit indices too.
    if constexpr (!std::is_same_v<Index, std::uint32_t>) {
        const auto wide = node_tree<T, Index>(img.data, pg2.parent);
        bool same = wide.size() == expected.size();
        for (std::size_t i = 0; same && i < wide.size(); ++i)
            same = wide[i].first == expected[i].first && wide[i].second == expected[i].second;
        expect(same, what + ": node_tree with 64-bit indices");
    }
}

const Connectivity kAll[] = {Connectivity::C4, Connectivity::C8, Connectivity::C6, Connectivity::C26};

void test_random(std::mt19937_64& rng) {
    std::uniform_int_distribution<int> extent2(1, 30), extent3(1, 9), tile(3, 60), parts(1, 9);
    for (Connectivity c : kAll)
        for (int levels : {3, 256, 65536})
            for (int iter = 0; iter < 25; ++iter) {
                const Shape s = is_3d(c) ? Shape{{extent3(rng), extent3(rng), extent3(rng)}}
                                         : Shape{{extent2(rng), extent2(rng), 1}};
                Image<std::uint16_t> img(s);
                std::uniform_int_distribution<int> value(0, levels - 1);
                for (auto& v : img.data) v = static_cast<std::uint16_t>(value(rng));
                const unsigned k = static_cast<unsigned>(parts(rng));
                const std::size_t max_tile = static_cast<std::size_t>(tile(rng));
                check_partition(img, c, max_tile, k, topology_for(iter),
                                std::string(name(c)) + " random " + std::to_string(s.size[0]) + "x" +
                                    std::to_string(s.size[1]) + "x" + std::to_string(s.size[2]) + " levels " +
                                    std::to_string(levels) + " tile " + std::to_string(max_tile) + " k " +
                                    std::to_string(k),
                                static_cast<QuantileMethod>(iter % 2));
            }
}

// Few distinct values: one value, two values in blobs, one value with a few
// other pixels, for every value type (doubles and 64-bit values included:
// their keys are as wide as the quantile key's value part). The parts must
// be balanced (check_partition) whatever the values.
template <class T, class Index = std::uint32_t>
void test_flat(std::mt19937_64& rng) {
    std::uniform_int_distribution<int> parts(1, 64);
    for (Connectivity c : kAll)
        for (int kind = 0; kind < 3; ++kind)
            for (int iter = 0; iter < 6; ++iter) {
                const Shape s = is_3d(c) ? Shape{{12, 10, 9}} : Shape{{37, 29, 1}};
                Image<T> img(s);
                std::fill(img.data.begin(), img.data.end(), T(5));
                if (kind == 1) {  // two values, in blobs
                    const auto noise = quantize_u16(power_law_noise(is_3d(c) ? Shape{{16, 16, 16}} : Shape{{64, 32, 1}},
                                                                    2.0, rng()));
                    for (int z = 0; z < s.size[2]; ++z)
                        for (int y = 0; y < s.size[1]; ++y)
                            for (int x = 0; x < s.size[0]; ++x)
                                img.at(x, y, z) = noise.at(x, y, z) > 32768 ? T(7) : T(3);
                } else if (kind == 2) {  // one value, a few other pixels
                    std::uniform_int_distribution<std::size_t> pos(0, img.data.size() - 1);
                    for (int i = 0; i < 5; ++i) img.data[pos(rng)] = static_cast<T>(rng() % 200);
                }
                const unsigned k = static_cast<unsigned>(parts(rng));
                for (int m = 0; m < 2; ++m)
                    check_partition<Index>(img, c, 40, k, topology_for(m + iter),
                                           std::string(name(c)) + " " + typeid(T).name() + " flat kind " +
                                               std::to_string(kind) + " k " + std::to_string(k),
                                           static_cast<QuantileMethod>(m));
            }
}

void test_noise() {
    const auto img2 = quantize_u16(power_law_noise(Shape{{512, 256, 1}}, 2.0, 11));
    const auto img3 = quantize_u16(power_law_noise(Shape{{64, 64, 32}}, 2.0, 12));
    for (Connectivity c : kAll)
        for (unsigned k : {1u, 3u, 4u, 8u, 64u})
            for (int m = 0; m < 2; ++m)
                check_partition(is_3d(c) ? img3 : img2, c, kMaxTilePixels16, k, topology_for(m + static_cast<int>(k)),
                                std::string(name(c)) + " noise k " + std::to_string(k),
                                static_cast<QuantileMethod>(m));
}

// 32-bit values: value ranges of parts above 2^16 (radix sort in the part max-trees).
void test_wide(std::mt19937_64& rng) {
    for (Connectivity c : kAll)
        for (unsigned k : {1u, 2u, 5u}) {
            const Shape s = is_3d(c) ? Shape{{14, 11, 9}} : Shape{{41, 33, 1}};
            Image<std::uint32_t> img(s);
            for (auto& v : img.data) v = static_cast<std::uint32_t>(rng());
            for (int i = 0; i < 40; ++i) img.data[rng() % img.data.size()] = img.data[rng() % img.data.size()];
            check_partition(img, c, 50, k, topology_for(static_cast<int>(k)), std::string(name(c)) + " 32-bit k " + std::to_string(k));
        }
}

// 64-bit indices.
void test_index_types(std::mt19937_64& rng) {
    std::uniform_int_distribution<int> extent2(1, 40), extent3(1, 11), tile(3, 60), parts(1, 12);
    for (Connectivity c : kAll)
        for (int levels : {1, 3, 256})
            for (int iter = 0; iter < 12; ++iter) {
                const Shape s = is_3d(c) ? Shape{{extent3(rng), extent3(rng), extent3(rng)}}
                                         : Shape{{extent2(rng), extent2(rng), 1}};
                Image<std::uint16_t> img(s);
                std::uniform_int_distribution<int> value(0, levels - 1);
                for (auto& v : img.data) v = static_cast<std::uint16_t>(value(rng));
                const unsigned k = static_cast<unsigned>(parts(rng));
                const std::size_t max_tile = static_cast<std::size_t>(tile(rng));
                const auto method = static_cast<QuantileMethod>(iter % 2);
                const std::string what = std::string(name(c)) + " index types " + std::to_string(s.size[0]) + "x" +
                                         std::to_string(s.size[1]) + "x" + std::to_string(s.size[2]) + " levels " +
                                         std::to_string(levels) + " k " + std::to_string(k);
                check_partition<std::uint64_t>(img, c, max_tile, k, topology_for(iter), what, method);
            }
    // 32-bit values, 64-bit indices.
    Image<std::uint32_t> img(Shape{{37, 23, 1}});
    for (auto& v : img.data) v = static_cast<std::uint32_t>(rng() % 50);
    for (unsigned k : {1u, 4u, 9u}) {
        check_partition<std::uint64_t>(img, Connectivity::C8, 40, k, topology_for(static_cast<int>(k)),
                                       "32-bit values, 64-bit index k " + std::to_string(k));
    }
}

// Floating-point and signed values: negatives, both zeros, many ties, noise.
template <class T>
void test_float_values(std::mt19937_64& rng) {
    std::uniform_int_distribution<int> extent2(1, 34), extent3(1, 10), tile(3, 60), parts(1, 12);
    for (Connectivity c : kAll)
        for (int levels : {1, 4, 300})
            for (int iter = 0; iter < 10; ++iter) {
                const Shape s = is_3d(c) ? Shape{{extent3(rng), extent3(rng), extent3(rng)}}
                                         : Shape{{extent2(rng), extent2(rng), 1}};
                Image<T> img(s);
                std::uniform_int_distribution<int> value(0, levels - 1);
                for (auto& v : img.data) {
                    const int x = value(rng);
                    if constexpr (std::is_floating_point_v<T>)
                        v = x == 1 ? T(-0.0) : static_cast<T>(x - levels / 2) * T(0.37);
                    else
                        v = static_cast<T>(x - levels / 2);
                }
                const unsigned k = static_cast<unsigned>(parts(rng));
                check_partition(img, c, static_cast<std::size_t>(tile(rng)), k, topology_for(iter),
                                std::string(name(c)) + " " + typeid(T).name() + " levels " + std::to_string(levels) +
                                    " k " + std::to_string(k),
                                static_cast<QuantileMethod>(iter % 2));
            }
    if constexpr (std::is_floating_point_v<T>) {
        const auto noise2 = power_law_noise(Shape{{256, 128, 1}}, 2.0, 21);
        const auto noise3 = power_law_noise(Shape{{32, 32, 32}}, 2.0, 22);
        for (Connectivity c : kAll) {
            const auto& noise = is_3d(c) ? noise3 : noise2;
            Image<T> img(noise.shape);
            for (std::size_t i = 0; i < img.data.size(); ++i) img.data[i] = static_cast<T>(noise.data[i]);
            for (unsigned k : {1u, 4u, 13u})
                for (int m = 0; m < 2; ++m)
                    check_partition(img, c, kMaxTilePixels16, k, topology_for(m + static_cast<int>(k)),
                                    std::string(name(c)) + " " + typeid(T).name() + " noise k " + std::to_string(k),
                                    static_cast<QuantileMethod>(m));
        }
    }
}

}  // namespace

int main(int argc, char** argv) {
    pmt::testing::parse_args(argc, argv);
    std::mt19937_64 rng(2024);
    test_random(rng);
    test_flat<std::uint16_t>(rng);
    test_flat<float>(rng);
    test_index_types(rng);
    test_float_values<float>(rng);
    if (!pmt::testing::quick) {
        test_flat<std::uint8_t>(rng);
        test_flat<std::uint32_t>(rng);
        test_flat<double>(rng);
        test_flat<std::int64_t>(rng);
        test_flat<std::uint64_t>(rng);
        test_flat<double, std::uint64_t>(rng);
        test_flat<std::uint64_t, std::uint64_t>(rng);
        test_noise();
        test_wide(rng);
        test_float_values<double>(rng);
        test_float_values<std::int16_t>(rng);
    }
    if (failures) {
        std::cerr << failures << " failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "all partition tests passed\n";
    return EXIT_SUCCESS;
}
