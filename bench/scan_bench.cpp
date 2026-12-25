// Tree scans on a large 2D max-tree (4-connectivity, power-law noise with
// beta = 2; the tree comes from image_maxtree, injective):
//   sort_edges: the edges by parent, once per run, shared by the two
//               contractions below
//   leaffix:    area of every node (tree contraction)
//   rootfix:    depth of every node (tree contraction)
// Every depth must be 1 + its parent's (1 at a root), and every area 1 + its
// children's areas.
//
// Usage: scan_bench [log2 pixels = 28] [reps = 3] [threads = all] [u32|float = u32]
// Times are the median of `reps` runs; throughput in megapixels per second.
// The default, 2^28 pixels (16384 x 16384), needs more than 15 GiB, mostly to
// build the max-tree (the peak after each phase is printed).
// Last, the transparent huge page mode and how much of the attribute arrays
// (area, depth) and of the parents is in huge pages (Linux: page by page with
// root, else a lower bound from /proc/self/smaps).

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <span>
#include <sstream>
#include <string>
#include <vector>


#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/leaffix.hpp"
#include "pmt/attribute/rootfix.hpp"
#include "pmt/common/buffer.hpp"
#include "pmt/common/connectivity.hpp"
#include "pmt/part_trees/part_maxtrees.hpp"
#include "pmt/partition/partition.hpp"
#include "pmt/tile/tile_maxtrees.hpp"
#include "pmt/tile/tiling.hpp"
#include "support/noise.hpp"

namespace {

using namespace pmt;
using Index = std::uint32_t;
using Clock = std::chrono::steady_clock;

double ms_since(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

double median(std::vector<double> t) {
    std::sort(t.begin(), t.end());
    return t[t.size() / 2];
}

// Peak resident memory of this process (Linux), in GiB; 0 if unknown.
double peak_gib() {
    std::ifstream f("/proc/self/status");
    std::string line;
    while (std::getline(f, line))
        if (line.rfind("VmHWM:", 0) == 0) return std::stod(line.substr(6)) / (1024.0 * 1024.0);
    return 0;
}

// The transparent huge page mode (the bracketed word of
// /sys/kernel/mm/transparent_hugepage/enabled), or "unknown".
std::string thp_mode() {
    std::ifstream f("/sys/kernel/mm/transparent_hugepage/enabled");
    std::string line;
    if (!std::getline(f, line)) return "unknown";
    const auto a = line.find('['), b = line.find(']');
    return a != std::string::npos && b != std::string::npos && a < b ? line.substr(a + 1, b - a - 1) : line;
}

// Bytes of [p, p + bytes) in transparent huge pages, and whether the count
// is exact. Exact: page by page, the page frame from /proc/self/pagemap and
// its THP flag (bit 22) from /proc/kpageflags (both need root for the frame
// numbers). Otherwise from /proc/self/smaps, counting only the mappings that
// hold nothing but the array (a large array is mapped apart by malloc; a
// smaller one shares the heap with other data, which may be in huge pages
// while the array is not), so a lower bound.
struct HugePages {
    std::size_t bytes = 0;
    bool exact = false;
    bool known = false;
};

HugePages huge_pages(const void* p, std::size_t bytes) {
    HugePages r;
    const std::uintptr_t page = 4096;
    const auto lo = reinterpret_cast<std::uintptr_t>(p), hi = lo + bytes;
    const std::uintptr_t first = lo / page, last = (hi + page - 1) / page;  // pages [first, last)
    {
        std::ifstream map("/proc/self/pagemap", std::ios::binary), flags("/proc/kpageflags", std::ios::binary);
        if (map && flags) {
            std::vector<std::uint64_t> entries(last - first);
            map.seekg(static_cast<std::streamoff>(first * 8));
            map.read(reinterpret_cast<char*>(entries.data()), static_cast<std::streamsize>(entries.size() * 8));
            bool frames = map.good();
            std::size_t present = 0, zero_frames = 0;
            for (std::size_t i = 0; frames && i < entries.size(); ++i) {
                const std::uint64_t e = entries[i];
                if (!(e >> 63)) continue;  // not present
                ++present;
                const std::uint64_t pfn = e & ((std::uint64_t{1} << 55) - 1);
                if (pfn == 0) {
                    ++zero_frames;  // frame numbers hidden (no CAP_SYS_ADMIN)
                    continue;
                }
                std::uint64_t f = 0;
                flags.seekg(static_cast<std::streamoff>(pfn * 8));
                flags.read(reinterpret_cast<char*>(&f), 8);
                if (!flags) {
                    frames = false;
                    break;
                }
                if ((f >> 22) & 1) {
                    const std::uintptr_t a = std::max(lo, (first + i) * page);
                    const std::uintptr_t b = std::min(hi, (first + i + 1) * page);
                    r.bytes += b - a;
                }
            }
            if (frames && (present == 0 || zero_frames < present)) {
                r.exact = r.known = true;
                return r;
            }
            r.bytes = 0;
        }
    }
    std::ifstream f("/proc/self/smaps");
    if (!f) return r;
    r.known = true;
    bool inside = false;
    std::string line;
    while (std::getline(f, line)) {
        const auto dash = line.find('-'), space = line.find(' ');
        if (dash != std::string::npos && space != std::string::npos && dash < space &&
            line.find_first_not_of("0123456789abcdef") == dash) {
            // A mapping's header: "start-end perms offset dev inode path".
            const auto start = std::stoull(line.substr(0, dash), nullptr, 16);
            const auto end = std::stoull(line.substr(dash + 1, space - dash - 1), nullptr, 16);
            inside = start >= first * page && end <= last * page;
        } else if (inside && line.rfind("AnonHugePages:", 0) == 0) {
            std::istringstream in(line.substr(14));
            std::size_t kib = 0;
            in >> kib;
            r.bytes += kib * 1024;
        }
    }
    r.bytes = std::min(r.bytes, bytes);
    return r;
}

// "<name>: x of y MiB in huge pages (z%)".
void print_huge_pages(const char* name, const void* p, std::size_t bytes) {
    const HugePages h = huge_pages(p, bytes);
    std::cout << "  " << std::left << std::setw(8) << name << std::right;
    if (!h.known) {
        std::cout << "huge pages unknown (no /proc/self/pagemap or smaps)\n";
        return;
    }
    const auto mib = [](std::size_t b) { return static_cast<double>(b) / (1024.0 * 1024.0); };
    std::cout << (h.exact ? "" : "at least ") << mib(h.bytes) << " of " << mib(bytes) << " MiB in huge pages ("
              << (bytes ? 100.0 * static_cast<double>(h.bytes) / static_cast<double>(bytes) : 0.0) << "%)"
              << (h.exact ? "" : ", from smaps (no root: page frames hidden)") << '\n';
}

// The noise scaled to the full range of 32-bit values (as in maxtree_bench).
Image<std::uint32_t> to_u32(const Image<float>& noise) {
    Image<std::uint32_t> image(noise.shape);
    const auto [lo, hi] = std::minmax_element(noise.data.begin(), noise.data.end());
    const double scale = 4294967295.0 / (static_cast<double>(*hi) - *lo);
    for (std::size_t i = 0; i < image.data.size(); ++i)
        image.data[i] = static_cast<std::uint32_t>((static_cast<double>(noise.data[i]) - *lo) * scale);
    return image;
}

// Max-tree parents of the image (injective, 4-connectivity, k = threads parts):
// image_maxtree in its two steps, freeing the tile trees in between (the
// part max-trees do not need them), which lowers the peak memory.
template <class T>
Buffer<Index> maxtree(const Image<T>& image, unsigned threads) {
    PartitionedGraph<pixel_code_t<T>, Index> pg;
    {
        const auto tiles = make_tiles(image.shape);
        const auto trees = compute_tile_maxtrees(image.view(), tiles, Connectivity::C4);
        std::cout << "  tile trees: peak memory so far " << peak_gib() << " GiB" << std::endl;
        partition_graph(image.view(), trees, Connectivity::C4, threads, pg);
        std::cout << "  partition:  peak memory so far " << peak_gib() << " GiB" << std::endl;
    }
    PartWorkspace<Index> ws;
    part_maxtrees(image.view(), pg, ws);
    std::cout << "  part trees: peak memory so far " << peak_gib() << " GiB" << std::endl;
    return std::move(pg.parent);
}

}  // namespace

int main(int argc, char** argv) {
    const int log2_pixels = argc > 1 ? std::atoi(argv[1]) : 28;
    const int reps = argc > 2 ? std::max(1, std::atoi(argv[2])) : 3;
    const unsigned available = static_cast<unsigned>(pmt::numa::available_threads());
    const unsigned threads = argc > 3 ? std::max(1, std::atoi(argv[3])) : available;
    const std::string type = argc > 4 ? argv[4] : "u32";
    if (log2_pixels < 2 || log2_pixels > 31 || (type != "u32" && type != "float")) {
        std::cerr << "usage: scan_bench [log2 pixels = 28] [reps = 3] [threads = all] [u32|float = u32]\n";
        return EXIT_FAILURE;
    }
    pmt::numa::ThreadLimit limit(threads);

    const int w = 1 << ((log2_pixels + 1) / 2), h = 1 << (log2_pixels / 2);
    const std::size_t n = static_cast<std::size_t>(w) * h;
    std::cout << "scan_bench: " << w << "x" << h << " (2^" << log2_pixels << " = " << n << " pixels), "
              << type << " power-law noise (beta 2), 4-connectivity, " << threads << " threads (of " << available
              << "), NUMA nodes " << numa::Topology::system()->size() << ", median of " << reps << "\n"
              << "parallel loops: " << pmt::numa::parallel_backend() << "\n"
              << std::fixed << std::setprecision(1);

    auto t0 = Clock::now();
    Buffer<Index> parent;
    {
        Image<float> noise = power_law_noise(Shape{{w, h, 1}}, 2.0, 1);
        std::cout << "noise:    " << ms_since(t0) / 1000 << " s (peak memory so far " << peak_gib() << " GiB)"
                  << std::endl;
        t0 = Clock::now();
        if (type == "float") {
            parent = maxtree(noise, threads);
        } else {
            const Image<std::uint32_t> image = to_u32(noise);
            noise = Image<float>();
            t0 = Clock::now();
            parent = maxtree(image, threads);
        }
        std::cout << "max-tree: " << ms_since(t0) << " ms (image_maxtree, injective; peak memory so far "
                  << peak_gib() << " GiB)" << std::endl;
    }
    const std::span<const Index> P(parent.data(), parent.size());
    const auto one = [](Index) { return std::uint32_t{1}; };
    const auto add = [](std::uint32_t a, std::uint32_t b) { return a + b; };

    Buffer<std::uint32_t> area(n), depth(n);  // written in full by every run
    std::vector<double> sort_ms, leaffix_ms, rootfix_ms;
    for (int r = 0; r < reps; ++r) {
        {
            auto t = Clock::now();
            const Buffer<TreeEdge<Index>> sorted = sort_edges<Index>(P);
            const std::span<const TreeEdge<Index>> edges(sorted.data(), sorted.size());
            sort_ms.push_back(ms_since(t));
            t = Clock::now();
            leaffix<Index>(edges, std::span<std::uint32_t>(area), one, add);
            leaffix_ms.push_back(ms_since(t));
            t = Clock::now();
            rootfix<Index>(edges, std::span<std::uint32_t>(depth), one, add);
            rootfix_ms.push_back(ms_since(t));
        }
        std::cout << "  run " << r + 1 << ": sort " << sort_ms.back() << ", leaffix " << leaffix_ms.back()
                  << ", rootfix " << rootfix_ms.back()
                  << " ms (peak memory so far " << peak_gib() << " GiB)" << std::endl;
    }

    // Checks: depth(v) = depth(parent) + 1 (1 at a root) and area(v) = 1 + the
    // areas of v's children at every node (which only the true depths and
    // areas satisfy), so the roots' areas sum to n.
    bool depth_ok = true;
    for (std::size_t v = 0; v < n && depth_ok; ++v)
        depth_ok = depth[v] == (P[v] == v ? 1u : depth[P[v]] + 1u);
    bool area_ok = true;
    {
        Buffer<std::uint32_t> expect(n, 1);
        std::uint64_t roots_area = 0;
        for (std::size_t v = 0; v < n; ++v) {
            if (P[v] != v) expect[P[v]] += area[v];
            else roots_area += area[v];
        }
        area_ok = expect == area && roots_area == n;
    }
    const std::uint32_t max_depth = *std::max_element(depth.begin(), depth.end());

    std::vector<double> sort_leaffix, sort_rootfix, sort_both;
    for (int r = 0; r < reps; ++r) {
        sort_leaffix.push_back(sort_ms[r] + leaffix_ms[r]);
        sort_rootfix.push_back(sort_ms[r] + rootfix_ms[r]);
        sort_both.push_back(sort_ms[r] + leaffix_ms[r] + rootfix_ms[r]);
    }
    // Throughput: pixels per second, in megapixels.
    const auto mps = [&](double ms) { return static_cast<double>(n) / (ms * 1e3); };
    const auto row = [&](const char* name, const std::vector<double>& t) {
        const double ms = median(t);
        std::cout << "  " << std::left << std::setw(34) << name << std::right << std::setw(11) << ms
                  << std::setw(14) << mps(ms) << '\n';
    };
    std::cout << "\n  every pixel                         median ms   megapixel/s\n";
    row("sort_edges (once per tree)", sort_ms);
    row("leaffix: area", leaffix_ms);
    row("rootfix: depth", rootfix_ms);
    std::cout << "  totals\n";
    row("  sort + leaffix (area)", sort_leaffix);
    row("  sort + rootfix (depth)", sort_rootfix);
    row("  sort + leaffix + rootfix", sort_both);
    std::cout << "\n  max depth " << max_depth << ", depths " << (depth_ok ? "consistent" : "WRONG") << ", areas "
              << (area_ok ? "consistent" : "WRONG") << ", peak memory " << peak_gib() << " GiB\n";
    // All three are Buffers: huge pages with THP mode "always" or "madvise".
    std::cout << "\n  transparent huge pages: " << thp_mode() << '\n';
    print_huge_pages("area", area.data(), area.size() * sizeof(std::uint32_t));
    print_huge_pages("depth", depth.data(), depth.size() * sizeof(std::uint32_t));
    print_huge_pages("parent", parent.data(), parent.size() * sizeof(Index));
    const bool ok = depth_ok && area_ok;
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
