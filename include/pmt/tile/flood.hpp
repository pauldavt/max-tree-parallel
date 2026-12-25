#pragma once

// Max-tree of a tile by flooding with a bitset rank queue.

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "pmt/common/connectivity.hpp"
#include "pmt/common/image.hpp"
#include "pmt/tile/maxtree_types.hpp"
#include "pmt/tile/rank_queue.hpp"
#include "pmt/tile/sort.hpp"

namespace pmt {

// Reusable buffers for compute_maxtree. Reusing one workspace per thread avoids
// allocating (and page-faulting) fresh memory for every tile.
template <class Index>
struct MaxTreeWorkspace {
    std::vector<Index> sort_buffer;
    std::vector<std::uint32_t> sort_keys;
    // One bit per pixel, pixel i at bit 64 + i: a zero word before the
    // pixels and one after, so that flood reads the rows of a pixel's
    // neighbours without range checks.
    std::vector<std::uint64_t> visited;
    std::vector<std::uint8_t> border;        // per pixel: which tile faces it touches
    Shape border_shape{{0, 0, 0}};           // shape `border` was computed for
    RankQueue queue;

    void prepare(const Shape& shape) {
        const std::size_t n = shape.count();
        if (sort_keys.size() < n) sort_keys.resize(n);
        visited.assign((n + 63) / 64 + 2, 0);
        queue.reserve(n);
        if (shape == border_shape) return;
        // Bits: 1 x == 0, 2 x == w-1, 4 y == 0, 8 y == h-1, 16 z == 0, 32 z == d-1.
        border.resize(n);
        border_shape = shape;
        const int w = shape.size[0], h = shape.size[1], d = shape.size[2];
        std::size_t i = 0;
        for (int z = 0; z < d; ++z)
            for (int y = 0; y < h; ++y) {
                const unsigned yz = (y == 0 ? 4u : 0u) | (y == h - 1 ? 8u : 0u) | (z == 0 ? 16u : 0u) |
                                    (z == d - 1 ? 32u : 0u);
                for (int x = 0; x < w; ++x)
                    border[i++] = static_cast<std::uint8_t>(yz | (x == 0 ? 1u : 0u) | (x == w - 1 ? 2u : 0u));
            }
    }
};

namespace detail {

// The neighbours of connectivity C as rows along x: row j holds the
// neighbours (dx, dy_j, dz_j) for the dx in bits `used` (bit dx + 1), and
// gets bits 3j .. 3j + 2 of a neighbour mask. The rows and bits follow
// neighbor_offsets<C>(), so lowest bit first is that order.
struct NeighborRow {
    int dy, dz;
    std::uint32_t used;
};

template <Connectivity C>
constexpr auto neighbor_rows() {
    if constexpr (C == Connectivity::C4)
        return std::array<NeighborRow, 3>{{{0, 0, 0b101}, {-1, 0, 0b010}, {1, 0, 0b010}}};
    else if constexpr (C == Connectivity::C8)
        return std::array<NeighborRow, 3>{{{0, 0, 0b101}, {-1, 0, 0b111}, {1, 0, 0b111}}};
    else if constexpr (C == Connectivity::C6)
        return std::array<NeighborRow, 5>{
            {{0, 0, 0b101}, {-1, 0, 0b010}, {1, 0, 0b010}, {0, -1, 0b010}, {0, 1, 0b010}}};
    else {
        std::array<NeighborRow, 9> a{};
        std::size_t j = 0;
        for (int dz = -1; dz <= 1; ++dz)
            for (int dy = -1; dy <= 1; ++dy) a[j++] = {dy, dz, dy == 0 && dz == 0 ? 0b101u : 0b111u};
        return a;
    }
}

// The flooding walk of compute_maxtree, specialized per connectivity C and
// number of queue levels L (0: run-time). On entry parent[p] holds the rank of
// p; a pixel's rank is only read before it is visited, and its parent only
// written after, so the two share the array.
template <Connectivity C, std::size_t L, class Index>
void flood(const Shape& shape, std::span<Index> parent, std::span<const Index> order, MaxTreeWorkspace<Index>& ws) {
    constexpr const auto& offsets = neighbor_offsets<C>();
    constexpr std::size_t nnb = offsets.size();
    constexpr auto need = [] {  // border bits that exclude each neighbour
        std::array<std::uint8_t, nnb> a{};
        for (std::size_t k = 0; k < nnb; ++k) {
            const Offset& o = offsets[k];
            a[k] = static_cast<std::uint8_t>((o.dx < 0 ? 1 : 0) | (o.dx > 0 ? 2 : 0) | (o.dy < 0 ? 4 : 0) |
                                             (o.dy > 0 ? 8 : 0) | (o.dz < 0 ? 16 : 0) | (o.dz > 0 ? 32 : 0));
        }
        return a;
    }();
    const std::ptrdiff_t w = shape.size[0], wh = w * shape.size[1];
    std::array<std::ptrdiff_t, nnb> delta{};
    for (std::size_t k = 0; k < nnb; ++k) delta[k] = offsets[k].dx + w * offsets[k].dy + wh * offsets[k].dz;

    Index* const rank = parent.data();  // shared, see above
    std::uint64_t* const visited = ws.visited.data() + 1;  // pixel 0 at bit 0
    const std::uint8_t* const border = ws.border.data();
    RankQueue::State queue = ws.queue.state();  // local copy, see RankQueue::State
    std::size_t cur = order[0];
    std::size_t cur_rank = 0;
    visited[cur >> 6] |= std::uint64_t{1} << (cur & 63);
    rank[cur] = static_cast<Index>(cur);  // the root is its own parent

    // Two ways to scan the neighbours of cur (per pixel, all neighbours but
    // about one turn out to be visited already). Measured on one thread over
    // power-law noise (the typical input) and on worst cases (white noise,
    // random checkerboards, cones, ramps, plateaus):
    //  - branches: test the neighbours one by one, unrolled at compile time,
    //    so each neighbour gets its own branches. Used in 2D: on smooth
    //    tiles (ramps, cones, plateaus) the branches are predicted and the
    //    scan stops at the first higher neighbour; rows took 1.1-1.8 of the
    //    time there for 8-connectivity (0.85-0.9 on noise, where branches do
    //    as well with the branch-free RankQueue::insert), and about 2 for
    //    4-connectivity.
    //  - rows: gather the visited bits of all neighbours into a mask without
    //    branches, a row along x (three neighbours) at a time, then walk its
    //    unvisited ones. Saves the mispredicted branch on where the
    //    unvisited neighbour is, and for 26-connectivity most instructions
    //    (9 row reads, not 26 tests). Used in 3D: against branches 0.7-0.75
    //    of the time for 26-connectivity and 0.95 for 6, on every input.
    //    (Testing one neighbour at a time without branches, as a mask, lies
    //    in between: 0.8 of branches for 26, slower than rows for 6.)
    constexpr bool use_rows = is_3d(C);

    // Visit unvisited neighbour q: queue it if it is lower; if it is higher,
    // queue cur and climb to q, returning true.
    auto visit = [&](std::size_t q) {
        const std::size_t q_rank = rank[q];
        if (q_rank > cur_rank) {
            queue.template insert<L>(cur_rank);
            cur = q;
            cur_rank = q_rank;
            return true;
        }
        queue.template insert<L>(q_rank);
        return false;
    };

    // Branches. Store a visited bit only when it was clear: an unconditional
    // store would make the next test of the same word wait for it.
    auto try_neighbor = [&]<std::size_t K>(unsigned b) {
        if (b & need[K]) return false;
        const std::size_t q = static_cast<std::size_t>(static_cast<std::ptrdiff_t>(cur) + delta[K]);
        std::uint64_t& word = visited[q >> 6];
        const std::uint64_t bit = std::uint64_t{1} << (q & 63);
        if (word & bit) return false;
        word |= bit;
        return visit(q);
    };
    auto climb_branches = [&]<std::size_t... K>(std::index_sequence<K...>) {
        const unsigned b = border[cur];
        return (try_neighbor.template operator()<K>(b) || ...);
    };

    // Rows (neighbor_rows<C>): a row of three neighbours is read from the two
    // words around it, aligned 64-bit loads (the stores of visited bits
    // forward to them, unlike to unaligned loads); a row of one neighbour
    // (dx = 0) is one bit of one word. A row outside the tile is replaced by
    // cur's row, which exists; allowed[b] then masks the neighbours outside
    // the tile, for border bits b.
    constexpr auto rows = neighbor_rows<C>();
    constexpr std::size_t nrows = rows.size();
    constexpr auto row_need = [&] {  // border bits that exclude each row
        std::array<std::uint8_t, nrows> a{};
        for (std::size_t j = 0; j < nrows; ++j)
            a[j] = static_cast<std::uint8_t>((rows[j].dy < 0 ? 4 : 0) | (rows[j].dy > 0 ? 8 : 0) |
                                             (rows[j].dz < 0 ? 16 : 0) | (rows[j].dz > 0 ? 32 : 0));
        return a;
    }();
    constexpr auto allowed = [&] {
        std::array<std::uint32_t, 64> a{};
        for (unsigned b = 0; b < 64; ++b)
            for (std::size_t j = 0; j < nrows; ++j)
                for (int dx = -1; dx <= 1; ++dx) {
                    if (!(rows[j].used >> (dx + 1) & 1)) continue;
                    const unsigned nd = row_need[j] | (dx < 0 ? 1u : 0u) | (dx > 0 ? 2u : 0u);
                    if ((b & nd) == 0) a[b] |= std::uint32_t{1} << (3 * j + static_cast<std::size_t>(dx + 1));
                }
        return a;
    }();
    std::array<std::ptrdiff_t, 3 * nrows> row_delta{};  // per mask bit: the neighbour's offset
    std::array<std::ptrdiff_t, nrows> row_mid{};        // per row: offset of its dx = 0 pixel
    for (std::size_t j = 0; j < nrows; ++j) {
        row_mid[j] = w * rows[j].dy + wh * rows[j].dz;
        for (std::size_t x = 0; x < 3; ++x) row_delta[3 * j + x] = row_mid[j] + static_cast<std::ptrdiff_t>(x) - 1;
    }
    auto bit = [visited](std::ptrdiff_t i) -> std::uint32_t {  // bit i, i >= 0
        const std::size_t u = static_cast<std::size_t>(i);
        return static_cast<std::uint32_t>(visited[u >> 6] >> (u & 63)) & 1u;
    };
    auto bits3 = [visited](std::ptrdiff_t i) -> std::uint32_t {  // bits i - 1 .. i + 1, i >= 0
        const std::size_t g = static_cast<std::size_t>(i + 63);    // bit i - 1, counted from visited - 1
        const std::uint64_t* v = visited - 1 + (g >> 6);
        const unsigned sh = static_cast<unsigned>(g & 63);
        return static_cast<std::uint32_t>((v[0] >> sh) | ((v[1] << 1) << (63 - sh))) & 7u;
    };
    auto fresh_rows = [&]<std::size_t... J>(std::index_sequence<J...>) {
        const unsigned b = border[cur];
        const std::ptrdiff_t c = static_cast<std::ptrdiff_t>(cur);
        std::uint32_t bits = 0;
        // Row J's middle pixel, or cur if the row is outside the tile.
        ((bits |= (rows[J].used == 0b010 ? bit(c + (row_mid[J] & -std::ptrdiff_t{(b & row_need[J]) == 0})) << 1
                                          : bits3(c + (row_mid[J] & -std::ptrdiff_t{(b & row_need[J]) == 0})))
                  << (3 * J)),
         ...);
        return ~bits & allowed[b];
    };
    auto climb_rows = [&] {
        for (std::uint32_t mask = fresh_rows(std::make_index_sequence<nrows>{}); mask != 0; mask &= mask - 1) {
            const std::size_t q =
                static_cast<std::size_t>(static_cast<std::ptrdiff_t>(cur) + row_delta[std::countr_zero(mask)]);
            visited[q >> 6] |= std::uint64_t{1} << (q & 63);
            if (visit(q)) return true;
        }
        return false;
    };

    for (;;) {
        // Visit the unvisited neighbours in order, until one is higher.
        bool climbed;
        if constexpr (use_rows) climbed = climb_rows();
        else climbed = climb_branches(std::make_index_sequence<nnb>{});
        if (climbed) continue;
        // cur is finished: its parent is the highest pixel still waiting.
        if (queue.template empty<L>()) break;
        cur_rank = queue.template pop_max<L>();
        const Index next = order[cur_rank];
        parent[cur] = next;
        cur = next;
    }
    ws.queue.set_state(queue);
}

template <Connectivity C, class Index>
void flood(const Shape& shape, std::span<Index> parent, std::span<const Index> order, MaxTreeWorkspace<Index>& ws) {
    if (ws.queue.levels() == RankQueue::kFixedLevels)
        flood<C, RankQueue::kFixedLevels, Index>(shape, parent, order, ws);
    else
        flood<C, 0, Index>(shape, parent, order, ws);
}

}  // namespace detail

// Computes the max-tree of image f (shape `shape`, linear index x + w*(y + h*z))
// by flooding:
//  1. Sort the pixels by value; give every pixel its unique rank.
//  2. Walk the image from the lowest pixel. From the current pixel, mark
//     unvisited neighbours visited; a neighbour of lower rank goes into a
//     priority queue of ranks, the first one of higher rank becomes the current
//     pixel (the old one goes into the queue). When the current pixel has no
//     unvisited neighbours left, it is finished: its parent is the highest-rank
//     pixel in the queue, which becomes the current pixel.
//     This gives a tree with one node per pixel, ordered by rank: the
//     injective max-tree.
// The per-pixel state of step 2 is bits (visited, queue) plus the rank, and the
// walk moves between neighbouring pixels: no union-find, few cache misses.
template <class T, class Index>
void compute_maxtree(std::span<const T> f, const Shape& shape, Connectivity conn, std::span<Index> parent,
                     std::span<Index> order, MaxTreeWorkspace<Index>& ws) {
    static_assert(std::is_unsigned_v<Index>);
    const std::size_t n = f.size();
    if (n != shape.count() || parent.size() != n || order.size() != n)
        throw std::invalid_argument("compute_maxtree: size mismatch");
    if (n == 0) throw std::invalid_argument("compute_maxtree: empty image");
    if (n - 1 > static_cast<std::size_t>(std::numeric_limits<Index>::max()))
        throw std::invalid_argument("compute_maxtree: image too large for index type");

    ws.prepare(shape);
    // Ranks go into parent; see detail::flood.
    if constexpr (std::is_integral_v<T> && std::is_unsigned_v<T> && sizeof(T) <= 2) {
        if (!detail::sort_and_rank_small<T, Index>(f, order, parent, std::span(ws.sort_keys.data(), n))) {
            if (ws.sort_buffer.size() < n) ws.sort_buffer.resize(n);
            detail::sort_by_value<T, Index>(f, order, std::span(ws.sort_buffer.data(), n));
            for (std::size_t r = 0; r < n; ++r) parent[order[r]] = static_cast<Index>(r);
        }
    } else {  // wider, signed or floating-point values: radix sort on sort_key
        thread_local std::vector<detail::SortItem<T, Index>> a, b;
        detail::radix_sort_keys<T, Index>(f, order, parent.data(), a, b);
    }

    switch (conn) {
        case Connectivity::C4: detail::flood<Connectivity::C4, Index>(shape, parent, order, ws); break;
        case Connectivity::C8: detail::flood<Connectivity::C8, Index>(shape, parent, order, ws); break;
        case Connectivity::C6: detail::flood<Connectivity::C6, Index>(shape, parent, order, ws); break;
        case Connectivity::C26: detail::flood<Connectivity::C26, Index>(shape, parent, order, ws); break;
    }
}

template <class T, class Index>
MaxTree<Index> compute_maxtree(std::span<const T> f, const Shape& shape, Connectivity conn) {
    MaxTree<Index> t;
    t.parent.resize(f.size());
    t.order.resize(f.size());
    MaxTreeWorkspace<Index> ws;
    compute_maxtree<T, Index>(f, shape, conn, t.parent, t.order, ws);
    return t;
}

}  // namespace pmt
