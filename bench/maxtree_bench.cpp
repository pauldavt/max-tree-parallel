// Max-tree of the whole image with this project's pipeline (tile max-trees,
// partition_graph, part_maxtrees), step by step, on power-law noise (beta 2);
// then the tree scans on the whole-image max-tree: the depth (rootfix) and area
// (leaffix) of every pixel, each step timed alone.
//
// Usage: maxtree_bench [log2 pixels = 24] [reps = 3] [threads = all] [options]
// Options, any of: u16 u32 f32 (value types), 2d4 2d8 3d6 3d26
// (connectivities; default: all of each), verify (compare the tree with the
// union-find reference, up to the choice of pixels among equal values).
// 2D images are 2^(n/2) x 2^(n - n/2); 3D images split n over three extents.
// Times are medians of `reps` runs, after one untimed run.
//
// The rows:
//   tile trees + boundaries: compute_tile_maxtrees + boundary (glue edges,
//                            boundary trees)
//   bounds:                  quantiles
//   partitioning:            assign + bisection
//   gather:                  count (edges per part and tile), offsets (with
//                            the allocation of the parts' graphs), number
//                            (node numbers within the parts), write (the
//                            edges)
//   sort, union-find:        part max-trees' edge sort and union-find with parents
//                            (slowest part; parts run in parallel), and the
//                            mean part's time, the largest part's edges over
//                            the mean part's
//   max-tree total:          end-to-end wall time of one run
//   rootfix (depth), leaffix (area): sort_edges + the scan
//   sort edges:              sort_edges alone (one sort shared by both scans)
//   leaffix, rootfix:        the scans alone, buffers allocated in each call
//   leaffix, rootfix, kept workspace: the same with a ScanWorkspace kept from
//                            run to run (contraction.hpp)
//   leaffix, rootfix phases: those runs split (ScanWorkspace::timings):
//                            group_edges, walks and select (all rounds),
//                            the finish pass, and the number of rounds
// All depths and areas must agree.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <span>
#include <string>
#include <type_traits>
#include <vector>


#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/leaffix.hpp"
#include "pmt/attribute/rootfix.hpp"
#include "pmt/common/buffer.hpp"
#include "pmt/common/connectivity.hpp"
#include "pmt/part_trees/part_maxtrees.hpp"
#include "pmt/parallel/numa.hpp"
#include "pmt/tile/tile_maxtree.hpp"
#include "pmt/tile/tiling.hpp"
#include "support/noise.hpp"
#include "support/maxtree_union_find.hpp"
#include "support/verify.hpp"

namespace {

using namespace pmt;
using Clock = std::chrono::steady_clock;

double ms_since(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

double median(std::vector<double> v) {
    if (v.empty()) return 0;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

// One row of the table: a step's times over the runs.
struct Row {
    const char* name;
    std::vector<double> ours;
    std::string detail;
};

// Our pipeline's step times over the runs.
struct OurTimes {
    std::vector<double> tiles, boundary, quantiles, assign, bisection, gather, sort, union_find, total;
    std::vector<double> sort_edges, leaffix, rootfix;  // the tree scans, each alone
    std::vector<double> leaffix_ws, rootfix_ws;        // the same with a ScanWorkspace kept from run to run
    struct Phases {                                    // their phases (ScanWorkspace::timings)
        std::vector<double> group, walks, select, finish;
        std::size_t rounds = 0;  // last run
        void add(const ScanWorkspace<std::uint32_t>::Timings& t) {
            group.push_back(t.group);
            walks.push_back(t.walks);
            select.push_back(t.select);
            finish.push_back(t.finish);
            rounds = t.rounds;
        }
    } leaffix_phases, rootfix_phases;
    std::vector<double> depth, area;                   // sort_edges + rootfix, sort_edges + leaffix
    std::vector<double> gather_count, gather_offsets, gather_number, gather_write;
    std::vector<double> sort_mean, union_find_mean;  // the mean part's (sort, union_find: the slowest part's)
    double edges_max_over_mean = 0;  // edges of the largest part over the mean part (last run)
};

// One run of our pipeline (tile trees, partition, part max-trees), then the edge
// sort, the areas (leaffix) and the depths (rootfix) in its tree, each timed
// alone, into pg, ws, depth and area; records the times if `record`.
template <class T>
void run_ours(const Image<T>& image, const std::vector<Box>& tiles, Connectivity conn, unsigned threads,
              PartitionedGraph<pixel_code_t<T>>& pg, PartWorkspace<>& ws, ScanWorkspace<std::uint32_t>& scan_ws,
              Buffer<std::uint32_t>& depth, Buffer<std::uint32_t>& area, OurTimes& t, bool record) {
    auto t0 = Clock::now();
    const auto trees = compute_tile_maxtrees(image.view(), tiles, conn);
    const double t_tiles = ms_since(t0);
    partition_graph(image.view(), trees, conn, threads, pg);
    part_maxtrees(image.view(), pg, ws);
    const double t_total = ms_since(t0);
    const std::span<const std::uint32_t> tree(pg.parent.data(), pg.parent.size());
    double t_sort = 0, t_leaffix = 0, t_rootfix = 0, t_leaffix_ws = 0, t_rootfix_ws = 0;
    ScanWorkspace<std::uint32_t>::Timings leaffix_phases, rootfix_phases;
    {
        // One edge sort, shared by the two scans (each scan copies it).
        t0 = Clock::now();
        const Buffer<TreeEdge<std::uint32_t>> edges = sort_edges<std::uint32_t>(tree);
        const std::span<const TreeEdge<std::uint32_t>> sorted(edges.data(), edges.size());
        t_sort = ms_since(t0);
        t0 = Clock::now();
        leaffix<std::uint32_t>(sorted, std::span<std::uint32_t>(area),
                               [](std::uint32_t) { return std::uint32_t{1}; },
                               [](std::uint32_t a, std::uint32_t b) { return a + b; });
        t_leaffix = ms_since(t0);
        t0 = Clock::now();
        rootfix<std::uint32_t>(sorted, std::span<std::uint32_t>(depth),
                               [](std::uint32_t) { return std::uint32_t{1}; },
                               [](std::uint32_t a, std::uint32_t b) { return a + b; });
        t_rootfix = ms_since(t0);
        // Again with scan_ws, kept from run to run (its pages faulted in by
        // the untimed first run), into the same arrays: the results agree.
        const auto topology = numa::Topology::system();
        t0 = Clock::now();
        leaffix<std::uint32_t>(sorted, std::span<std::uint32_t>(area),
                               [](std::uint32_t) { return std::uint32_t{1}; },
                               [](std::uint32_t a, std::uint32_t b) { return a + b; }, topology, &scan_ws);
        t_leaffix_ws = ms_since(t0);
        leaffix_phases = scan_ws.timings;
        t0 = Clock::now();
        rootfix<std::uint32_t>(sorted, std::span<std::uint32_t>(depth),
                               [](std::uint32_t) { return std::uint32_t{1}; },
                               [](std::uint32_t a, std::uint32_t b) { return a + b; }, topology, &scan_ws);
        t_rootfix_ws = ms_since(t0);
        rootfix_phases = scan_ws.timings;
    }
    if (!record) return;
    t.tiles.push_back(t_tiles);
    t.boundary.push_back(pg.timings.boundary);
    t.quantiles.push_back(pg.timings.quantiles);
    t.assign.push_back(pg.timings.assign);
    t.bisection.push_back(pg.timings.bisection);
    t.gather.push_back(pg.timings.gather);
    t.sort.push_back(ws.timings.sort);
    t.union_find.push_back(ws.timings.union_find);
    t.total.push_back(t_total);
    t.sort_edges.push_back(t_sort);
    t.leaffix.push_back(t_leaffix);
    t.rootfix.push_back(t_rootfix);
    t.leaffix_ws.push_back(t_leaffix_ws);
    t.rootfix_ws.push_back(t_rootfix_ws);
    t.leaffix_phases.add(leaffix_phases);
    t.rootfix_phases.add(rootfix_phases);
    t.depth.push_back(t_sort + t_rootfix);
    t.area.push_back(t_sort + t_leaffix);
    t.gather_count.push_back(pg.timings.gather_count);
    t.gather_offsets.push_back(pg.timings.gather_offsets);
    t.gather_number.push_back(pg.timings.gather_number);
    t.gather_write.push_back(pg.timings.gather_write);
    double sort_sum = 0, uf_sum = 0;
    for (const auto& p : ws.part_timings) sort_sum += p.sort, uf_sum += p.union_find;
    const double parts = static_cast<double>(std::max<std::size_t>(ws.part_timings.size(), 1));
    t.sort_mean.push_back(sort_sum / parts);
    t.union_find_mean.push_back(uf_sum / parts);
    std::size_t largest = 0;
    for (std::size_t p = 0; p + 1 < pg.offsets.size(); ++p) largest = std::max(largest, pg.offsets[p + 1] - pg.offsets[p]);
    t.edges_max_over_mean =
        pg.edges.empty() ? 0 : static_cast<double>(largest) * parts / static_cast<double>(pg.edges.size());
}

template <class T>
const char* type_name() {
    if constexpr (std::is_same_v<T, float>) return "float32";
    else if constexpr (sizeof(T) == 2) return "uint16";
    else return "uint32";
}

// Medians of named parts of a step, for the detail column.
std::string detail(std::initializer_list<std::pair<const char*, const std::vector<double>*>> parts) {
    std::string s;
    char buf[64];
    for (const auto& [name, v] : parts) {
        std::snprintf(buf, sizeof buf, "%s%s %.1f", s.empty() ? "" : ", ", name, median(*v));
        s += buf;
    }
    return s;
}

template <class T>
void run(const Image<T>& image, Connectivity conn, const char* conn_name, unsigned threads, int reps,
         bool verify) {
    const auto tiles = make_tiles(image.shape);
    PartitionedGraph<pixel_code_t<T>> pg;
    PartWorkspace<> ws;
    ScanWorkspace<std::uint32_t> scan_ws;
    OurTimes ours;
    // The attribute arrays are Buffers (huge pages also in THP madvise mode),
    // written in full by every run.
    Buffer<std::uint32_t> depth(image.data.size()), area(image.data.size());
    const int size[3] = {image.shape.size[0], image.shape.size[1], image.shape.size[2]};

    for (int r = -1; r < reps; ++r) {  // r == -1: untimed
        run_ours(image, tiles, conn, threads, pg, ws, scan_ws, depth, area, ours, r >= 0);
    }

    auto sum = [](const std::vector<double>& a, const std::vector<double>& b) {
        std::vector<double> s(a.size());
        for (std::size_t i = 0; i < a.size(); ++i) s[i] = a[i] + b[i];
        return s;
    };
    std::vector<Row> rows;
    rows.push_back({"tile trees + boundaries", sum(ours.tiles, ours.boundary),
                    detail({{"tiles", &ours.tiles}, {"boundary", &ours.boundary}})});
    rows.push_back({"bounds", ours.quantiles, "quantiles"});
    rows.push_back({"partitioning", sum(ours.assign, ours.bisection),
                    detail({{"assign", &ours.assign}, {"bisection", &ours.bisection}})});
    rows.push_back({"gather", ours.gather,
                    detail({{"count", &ours.gather_count},
                            {"offsets", &ours.gather_offsets},
                            {"number", &ours.gather_number},
                            {"write", &ours.gather_write}})});
    char balance[64];
    std::snprintf(balance, sizeof balance, "mean part %.1f, edges max/mean %.2f", median(ours.sort_mean),
                  ours.edges_max_over_mean);
    rows.push_back({"sort (slowest part)", ours.sort, balance});
    std::snprintf(balance, sizeof balance, "mean part %.1f, with parents", median(ours.union_find_mean));
    rows.push_back({"union-find (slowest part)", ours.union_find, balance});
    rows.push_back({"max-tree total", ours.total, ""});
    rows.push_back({"rootfix (depth)", ours.depth, "sort_edges + rootfix"});
    rows.push_back({"leaffix (area)", ours.area, "sort_edges + leaffix"});
    rows.push_back({"sort edges", ours.sort_edges, "sort_edges"});
    rows.push_back({"leaffix (area), no sort", ours.leaffix, "leaffix"});
    rows.push_back({"rootfix (depth), no sort", ours.rootfix, "rootfix"});
    rows.push_back({"leaffix, kept workspace", ours.leaffix_ws, "leaffix, ScanWorkspace reused"});
    rows.push_back({"rootfix, kept workspace", ours.rootfix_ws, "rootfix, ScanWorkspace reused"});
    const auto phases = [](const OurTimes::Phases& p) {
        return detail({{"group", &p.group}, {"walks", &p.walks}, {"select", &p.select}, {"finish", &p.finish}}) +
               ", " + std::to_string(p.rounds) + " rounds";
    };
    rows.push_back({"  leaffix phases", ours.leaffix_ws, phases(ours.leaffix_phases)});
    rows.push_back({"  rootfix phases", ours.rootfix_ws, phases(ours.rootfix_phases)});

    std::printf("\n%s %s: %dx%dx%d, %u threads, median of %d\n", conn_name, type_name<T>(), size[0], size[1],
                size[2], threads, reps);
    std::printf("  %-26s %9s   %s\n", "step", "ms", "detail");
    for (const Row& row : rows) std::printf("  %-26s %9.1f   %s\n", row.name, median(row.ours), row.detail.c_str());
    std::printf("  %-26s %9zu\n", "edges in parts", pg.edges.size());
    std::printf("  %-26s %9u\n", "max depth", *std::max_element(depth.begin(), depth.end()));
    std::printf("  %-26s %9u\n", "root area", *std::max_element(area.begin(), area.end()));

    if (verify) {
        const auto ref = compute_maxtree_union_find<T, std::uint32_t>(image.data, image.shape, conn);
        const auto expected = node_tree<T>(image.data, ref.parent);
        const bool ours_ok = node_tree<T>(image.data, pg.parent) == expected;
        std::printf("  verify: %s\n", ours_ok ? "OK" : "MISMATCH");
    }
    std::fflush(stdout);
}

Image<std::uint32_t> to_u32(const Image<float>& noise) {
    Image<std::uint32_t> image(noise.shape);
    const auto [lo, hi] = std::minmax_element(noise.data.begin(), noise.data.end());
    const double scale = 4294967295.0 / (static_cast<double>(*hi) - *lo);
    for (std::size_t i = 0; i < image.data.size(); ++i)
        image.data[i] = static_cast<std::uint32_t>((static_cast<double>(noise.data[i]) - *lo) * scale);
    return image;
}

}  // namespace

int main(int argc, char** argv) {
    const int log2_pixels = argc > 1 ? std::atoi(argv[1]) : 24;
    const int reps = argc > 2 ? std::max(1, std::atoi(argv[2])) : 3;
    const unsigned hw = static_cast<unsigned>(numa::Topology::system()->concurrency());
    const unsigned threads = argc > 3 && std::atoi(argv[3]) > 0 ? static_cast<unsigned>(std::atoi(argv[3])) : hw;
    if (log2_pixels < 6 || log2_pixels > 31) {
        std::fprintf(stderr, "log2 pixels must be in 6..31\n");
        return 1;
    }
    bool verify = false;
    std::vector<std::string> types, conns;
    for (int i = 4; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "verify") verify = true;
        else if (a == "u16" || a == "u32" || a == "f32") types.push_back(a);
        else if (a == "2d4" || a == "2d8" || a == "3d6" || a == "3d26") conns.push_back(a);
        else {
            std::fprintf(stderr, "unknown option %s\n", a.c_str());
            return 1;
        }
    }
    if (types.empty()) types = {"u16", "u32", "f32"};
    if (conns.empty()) conns = {"2d4", "2d8", "3d6", "3d26"};
    auto wanted = [](const std::vector<std::string>& v, const char* s) {
        return std::find(v.begin(), v.end(), s) != v.end();
    };

    numa::ThreadLimit limit(threads);

    const int n = log2_pixels;
    const Shape s2{{1 << (n / 2), 1 << (n - n / 2), 1}};
    const int a = n / 3, b = (n - a) / 2, c = n - a - b;
    const Shape s3{{1 << a, 1 << b, 1 << c}};
    std::printf("maxtree_bench: 2^%d pixels, %u threads (of %u), median of %d runs\n", n, threads, hw, reps);
    std::printf("parallel loops: %s\n", numa::parallel_backend());
    {
        // The NUMA layout the pipeline uses: its nodes and their threads.
        const numa::Topology& topology = *numa::Topology::system();
        std::printf("NUMA: %zu node(s):", topology.size());
        for (std::size_t i = 0; i < topology.size(); ++i)
            std::printf(" node %d (%d threads)", topology.node_id(i), topology.concurrency(i));
        std::printf("\n");
    }

    auto all_types = [&](auto convert, const char* type) {
        if (!wanted(types, type)) return;
        if (wanted(conns, "2d4") || wanted(conns, "2d8")) {
            const auto image = convert(power_law_noise(s2, 2.0, 1));
            if (wanted(conns, "2d4")) run(image, Connectivity::C4, "2d4", threads, reps, verify);
            if (wanted(conns, "2d8")) run(image, Connectivity::C8, "2d8", threads, reps, verify);
        }
        if (wanted(conns, "3d6") || wanted(conns, "3d26")) {
            const auto image = convert(power_law_noise(s3, 2.0, 2));
            if (wanted(conns, "3d6")) run(image, Connectivity::C6, "3d6", threads, reps, verify);
            if (wanted(conns, "3d26")) run(image, Connectivity::C26, "3d26", threads, reps, verify);
        }
    };
    all_types([](const Image<float>& f) { return quantize_u16(f); }, "u16");
    all_types([](const Image<float>& f) { return to_u32(f); }, "u32");
    all_types([](const Image<float>& f) { return f; }, "f32");
    return 0;
}
