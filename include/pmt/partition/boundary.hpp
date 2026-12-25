#pragma once

// Step 1 of partition_graph: the glue edges between tiles, and the boundary
// tree of each tile.
//
// Glue edges are pairs of neighbouring pixels in different tiles. The
// max-tree of a graph is that of its maximum spanning forest, for edge weights
// ordered by (key of the lower endpoint, key of the higher one), which are
// distinct; an edge that is the lowest of a cycle is in no such forest, and
// all of them can go at once. So a glue edge (p, q) is left out if a common
// neighbour r of p and q has a higher key than both: it is the lowest edge of
// triangle p, q, r. (With 4- or 6-connectivity, pixels have no common
// neighbours.) This needs injective tile trees (a canonical tree would link
// the pixels of a node through its first pixel, which may lie below the
// triangle's edges, so it would not keep the connections the rule relies on).
//
// Two passes over the tiles, as the endpoints of an edge lie in different
// tiles: find_glue keeps or drops every glue edge once (from the tile of its
// endpoint with the higher index) and marks both endpoints of the kept ones in
// a bitset over the image; after it has run for all tiles, reduce_tile builds
// each tile's boundary tree: the marked pixels and all their ancestors. Every
// other pixel already has its final parent (a face pixel whose glue edges
// were all left out needs no place in the boundary tree).

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "pmt/common/connectivity.hpp"
#include "pmt/common/image.hpp"
#include "pmt/partition/graph.hpp"
#include "pmt/tile/tile_maxtrees.hpp"

namespace pmt {

namespace detail {

// Linear index of every pixel of a tile of shape `tile` in an image of width
// w and height h, relative to the tile's first pixel.
template <class Index>
void tile_to_image_offsets(const Shape& tile, Index w, Index h, std::vector<Index>& out) {
    out.resize(tile.count());
    std::size_t i = 0;
    for (int z = 0; z < tile.size[2]; ++z)
        for (int y = 0; y < tile.size[1]; ++y) {
            const Index row = w * (static_cast<Index>(y) + h * static_cast<Index>(z));
            for (int x = 0; x < tile.size[0]; ++x) out[i++] = row + static_cast<Index>(x);
        }
}

// A tile within the image: global indices of its pixels, and its pixels on
// faces shared with other tiles.
template <class T, class Index>
struct TileFrame {
    PixelView<T> image;
    const Box& box;
    Index base;          // global index of the tile's first pixel
    const Index* off;    // tile index -> global index - base
    bool lo[3], hi[3];   // faces shared with another tile

    TileFrame(PixelView<T> img, const Box& b) : image(img), box(b) {
        const auto& o = box.origin;
        const auto& W = image.shape.size;
        const auto& s = box.shape.size;
        base = static_cast<Index>(image.index(o[0], o[1], o[2]));
        thread_local std::vector<Index> offset;
        thread_local Shape offset_tile{{0, 0, 0}}, offset_image{{0, 0, 0}};
        if (!(offset_tile == box.shape) || !(offset_image == image.shape)) {
            tile_to_image_offsets(box.shape, static_cast<Index>(W[0]), static_cast<Index>(W[1]), offset);
            offset_tile = box.shape;
            offset_image = image.shape;
        }
        off = offset.data();
        for (int a = 0; a < 3; ++a) {
            lo[a] = o[a] > 0;
            hi[a] = o[a] + s[a] < W[a];
        }
    }

    [[nodiscard]] Index global(std::size_t p) const { return static_cast<Index>(base + off[p]); }

    // Calls f(x, y, z, p) for every pixel on a shared face, once each, in
    // increasing p (tile coordinates x, y, z, tile index p).
    template <class F>
    void for_face_pixels(F&& f) const {
        const int w = box.shape.size[0], h = box.shape.size[1], d = box.shape.size[2];
        std::size_t p = 0;
        for (int z = 0; z < d; ++z)
            for (int y = 0; y < h; ++y) {
                const bool whole_row = (lo[1] && y == 0) || (hi[1] && y == h - 1) || (lo[2] && z == 0) ||
                                       (hi[2] && z == d - 1);
                if (whole_row) {
                    for (int x = 0; x < w; ++x) f(x, y, z, p + static_cast<std::size_t>(x));
                } else {
                    if (lo[0]) f(0, y, z, p);
                    if (hi[0] && (w > 1 || !lo[0])) f(w - 1, y, z, p + static_cast<std::size_t>(w - 1));
                }
                p += static_cast<std::size_t>(w);
            }
    }
};

inline void set_bit(std::uint64_t* bits, std::size_t i) {
    std::atomic_ref(bits[i >> 6]).fetch_or(std::uint64_t{1} << (i & 63), std::memory_order_relaxed);
}
inline bool get_bit(const std::uint64_t* bits, std::size_t i) { return (bits[i >> 6] >> (i & 63)) & 1; }

// Pass 1 for one tile: its glue edges to neighbours of lower index, into
// g.edges (with their values in g.global_values): only the kept ones, whose
// endpoints are marked in `marks`.
template <class T, class Index>
void find_glue(PixelView<T> image, const TileMaxTree<T>& tile, Connectivity conn,
               typename PartitionedGraph<T, Index>::TileGraph& g, std::uint64_t* marks) {
    const TileFrame<T, Index> f(image, tile.box);
    const auto& o = tile.box.origin;
    const auto& W = image.shape.size;
    const int w = tile.box.shape.size[0], h = tile.box.shape.size[1], d = tile.box.shape.size[2];
    const auto offsets = neighbor_offsets(conn);
    const PixelView<T> iv = image;
    const std::ptrdiff_t sy = W[0], sz = static_cast<std::ptrdiff_t>(W[0]) * W[1];

    // common[j]: offsets, from p, of the common neighbours of p and
    // p + offsets[j]; common_delta[j]: the same, as linear offsets.
    std::array<std::array<Offset, 26>, 26> common;
    std::array<std::array<std::ptrdiff_t, 26>, 26> common_delta;
    std::array<std::size_t, 26> n_common{};
    for (std::size_t j = 0; j < offsets.size(); ++j)
        for (const Offset& r : offsets) {
            const Offset rq{r.dx - offsets[j].dx, r.dy - offsets[j].dy, r.dz - offsets[j].dz};
            for (const Offset& b : offsets)
                if (b.dx == rq.dx && b.dy == rq.dy && b.dz == rq.dz) {
                    common[j][n_common[j]] = r;
                    common_delta[j][n_common[j]++] = r.dx + sy * r.dy + sz * r.dz;
                }
        }
    auto higher = [&](Index a, Index b) { return iv[a] > iv[b] || (iv[a] == iv[b] && a > b); };
    // Is glue edge (p, q = p + offsets[j]) kept? (ix, iy, iz): p in the image;
    // inner: p is not on the image border, so all its neighbours exist.
    auto kept = [&](int ix, int iy, int iz, bool inner, Index gp, Index gq, std::size_t j) {
        const Index top = higher(gp, gq) ? gp : gq;
        const T vt = iv[top];
        if (inner) {  // without branches: whether a neighbour is higher is unpredictable
            bool any_higher = false;
            for (std::size_t c = 0; c < n_common[j]; ++c) {
                const auto gr = static_cast<Index>(static_cast<std::ptrdiff_t>(gp) + common_delta[j][c]);
                const T vr = iv[gr];
                any_higher |= (vr > vt) | ((vr == vt) & (gr > top));
            }
            return !any_higher;
        }
        for (std::size_t c = 0; c < n_common[j]; ++c) {
            const Offset& r = common[j][c];
            const int rx = ix + r.dx, ry = iy + r.dy, rz = iz + r.dz;
            if (rx < 0 || ry < 0 || rz < 0 || rx >= W[0] || ry >= W[1] || rz >= W[2]) continue;
            const auto gr = static_cast<Index>(static_cast<std::ptrdiff_t>(gp) + common_delta[j][c]);
            if (higher(gr, top)) return false;
        }
        return true;
    };

    g.edges.clear();
    g.global_values.clear();
    f.for_face_pixels([&](int x, int y, int z, std::size_t p) {
        const Index gp = f.global(p);
        const int px = o[0] + x, py = o[1] + y, pz = o[2] + z;
        const bool inner = px > 0 && py > 0 && px + 1 < W[0] && py + 1 < W[1] &&
                           (!is_3d(conn) || (pz > 0 && pz + 1 < W[2]));
        for (std::size_t j = 0; j < offsets.size(); ++j) {
            const Offset& of = offsets[j];
            const int tx = x + of.dx, ty = y + of.dy, tz = z + of.dz;
            if (tx >= 0 && ty >= 0 && tz >= 0 && tx < w && ty < h && tz < d) continue;  // inside the tile
            const int ix = px + of.dx, iy = py + of.dy, iz = pz + of.dz;
            if (ix < 0 || iy < 0 || iz < 0 || ix >= W[0] || iy >= W[1] || iz >= W[2]) continue;
            const auto gq = static_cast<Index>(image.index(ix, iy, iz));
            if (gq > gp) continue;  // added by the other tile
            if (!kept(px, py, pz, inner, gp, gq, j)) continue;
            set_bit(marks, gp);
            set_bit(marks, gq);
            const T vp = iv[gp], vq = iv[gq];
            if (vq < vp || (vq == vp && gq < gp)) {
                g.edges.push_back({gq, gp});
                g.global_values.push_back(vq);
                g.global_values.push_back(vp);
            } else {
                g.edges.push_back({gp, gq});
                g.global_values.push_back(vp);
                g.global_values.push_back(vq);
            }
        }
    });
}

// Pass 2 for one tile, after find_glue for all tiles: the boundary tree of
// the glue edges' endpoints (marked in `marks`), its edges ("local edges", before the glue edges in g.edges), and
// the final parents of the pixels outside it.
template <class T, class Index>
void reduce_tile(PixelView<T> image, const TileMaxTree<T>& tile,
                 typename PartitionedGraph<T, Index>::TileGraph& g, Index* parent, const std::uint64_t* marks) {
    const TileFrame<T, Index> f(image, tile.box);
    const std::size_t n = tile.box.shape.count();

    // One byte per pixel (not bits: the ancestor loop below would wait on
    // read-modify-writes of shared words).
    thread_local std::vector<std::uint8_t> marked;
    marked.assign(n, 0);

    thread_local std::vector<std::uint16_t> glue_pixels;  // endpoints of glue edges, in the tile
    glue_pixels.clear();
    f.for_face_pixels([&](int, int, int, std::size_t p) {
        if (!get_bit(marks, f.global(p))) return;
        marked[p] = 1;
        glue_pixels.push_back(static_cast<std::uint16_t>(p));
    });

    // Ancestors, in decreasing order. A pixel's mark is final when it is
    // reached (its descendants come later in the order), so the marked
    // pixels are collected here, in decreasing order.
    const std::uint16_t* tp = tile.tree.parent.data();
    const std::uint16_t* order = tile.tree.order.data();
    thread_local std::vector<std::uint16_t> marked_desc;
    marked_desc.resize(n);
    std::size_t n_nodes = 0;
    std::uint8_t* m = marked.data();
    for (std::size_t i = n; i-- > 0;) {  // without branches: marks are unpredictable
        const std::size_t p = order[i];
        const std::uint8_t mp = m[p];
        m[tp[p]] |= mp;
        marked_desc[n_nodes] = static_cast<std::uint16_t>(p);
        n_nodes += mp;
    }

    // Local edges, in the tile's order, and the graph nodes, with their
    // positions in the tile and of the local edges' endpoints in `nodes`.
    // The glue edges (from find_glue) move behind the local edges.
    thread_local std::vector<BasicEdge<Index>> glue;
    glue.assign(g.edges.begin(), g.edges.end());
    thread_local std::vector<std::uint16_t> position;
    position.resize(n);
    // Sized for every pixel, then cut to size (cheaper than push_back).
    g.edges.resize(n);
    g.nodes.resize(n);
    g.node_values.resize(n);
    g.local_positions.resize(n);
    BasicEdge<Index>* edges = g.edges.data();
    Index* nodes = g.nodes.data();
    T* node_values = g.node_values.data();
    std::uint32_t* local_positions = g.local_positions.data();
    const T* tv = tile.values.data();
    std::size_t n_local = 0;
    for (std::size_t i = 0; i < n_nodes; ++i) {
        const std::size_t p = marked_desc[n_nodes - 1 - i];
        const Index gp = f.global(p);
        position[p] = static_cast<std::uint16_t>(i);
        if (tp[p] != p) {
            edges[n_local] = {f.global(tp[p]), gp};
            local_positions[n_local++] = std::uint32_t{position[tp[p]]} | std::uint32_t{position[p]} << 16;
        }
        nodes[i] = gp;
        node_values[i] = tv[p];
    }
    g.edges.resize(n_local);
    g.nodes.resize(n_nodes);
    g.node_values.resize(n_nodes);
    g.local_positions.resize(n_local);
    g.n_local = n_local;
    g.edges.insert(g.edges.end(), glue.begin(), glue.end());

    // Parents: final outside the boundary tree, self (unknown) inside.
    {
        const auto& W = image.shape.size;
        const int w = tile.box.shape.size[0], h = tile.box.shape.size[1], d = tile.box.shape.size[2];
        std::size_t p = 0;
        for (int z = 0; z < d; ++z)
            for (int y = 0; y < h; ++y) {
                const Index row = f.base + static_cast<Index>((static_cast<std::size_t>(z) * W[1] + y) * W[0]);
                Index* pr = parent + row;
                for (int x = 0; x < w; ++x, ++p)
                    pr[x] = m[p] ? static_cast<Index>(row + x) : f.global(tp[p]);
            }
    }

    g.face_positions.resize(glue_pixels.size());
    for (std::size_t i = 0; i < glue_pixels.size(); ++i) g.face_positions[i] = position[glue_pixels[i]];
}

}  // namespace detail

}  // namespace pmt
