// Python bindings (pybind11): module `pypmt`, built with the CMake option
// PMT_BUILD_PYTHON (default ON; built if Python and pybind11 are found).
// Images are NumPy arrays of shape (height, width) or (depth, height, width),
// C order, of dtype uint8, uint16, uint32, uint64, int8, int16, int32, int64,
// float32 or float64 (no NaN).
//
//   pypmt.maxtree(image, connectivity=None, threads=0) -> parents
//       The injective max-tree (one node per pixel) as an array of parent
//       indices (flat, C order) of the image's shape; the root is its own
//       parent.
//   pypmt.sort_edges(parents, threads=0) -> edges
//       The tree's edges (parent, child) sorted by parent, one per node (a
//       root's self-loop included), as an (n, 2) array of the parents'
//       dtype (uint32, or uint64 with PMT_PYTHON_INDEX64): the input of the leaffix and rootfix scans
//       (pmt_jit.Attribute.leaffix).
//   pypmt.area_filter(image, area, connectivity=None, rule="direct",
//                     threads=0, timings=False) -> filtered [, timings]
//       The area filter: "direct" (area opening: every pixel takes the value
//       of its nearest ancestor-or-self of area >= `area`) or "subtractive".
//       With timings=True also a dict of step times in milliseconds.
//   pypmt.direct_filter(image, edges, kept, threads=0) -> filtered
//       The direct filter (pmt::direct_filter): every pixel takes the value
//       of its nearest ancestor-or-self v with kept[v]. kept: a bool per
//       node, true at the roots (a pixel with no kept ancestor-or-self gets
//       the dtype's lowest value); edges: sort_edges(parents).
//   pypmt.direct_filter_increasing(image, edges, kept, threads=0) -> filtered
//       The same for an increasing kept (true at a node's parent whenever
//       true at the node, as attribute >= threshold for an attribute that
//       grows towards the root, like area and volume), and faster
//       (pmt::direct_filter_increasing); wrong if kept is not increasing.
//   pypmt.subtractive_filter(image, edges, kept, threads=0) -> filtered
//       The subtractive filter for any criterion: every node v that is not
//       kept (roots are) lowers its subtree by f(v) - f(parent(v)). kept
//       need not be closed under taking parents.
//
// connectivity: 4 or 8 for 2D images (default 4), 6 or 26 for 3D (default
// 6). threads: 0 for all. The GIL is released while the C++ code runs.
// Indices are uint32: images of 2^32 - 1 pixels or more need the CMake option
// PMT_PYTHON_INDEX64 (64-bit indices, built in addition).

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "pmt/attributes.hpp"
#include "pmt/common/buffer.hpp"
#include "pmt/filters.hpp"
#include "pmt/image.hpp"
#include "pmt/maxtree.hpp"
#include "pmt/parallel/numa.hpp"

namespace py = pybind11;

namespace {

using Clock = std::chrono::steady_clock;

double ms_since(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

// 64-bit indices, for images of 2^32 - 1 pixels or more, only when built
// with the CMake option PMT_PYTHON_INDEX64 (they double the compiled code).
#ifndef PMT_PYTHON_INDEX64
#define PMT_PYTHON_INDEX64 0
#endif

constexpr const char* kNoIndex64 =
    "images of 2^32 - 1 pixels or more, and uint64 indices, need pypmt built with PMT_PYTHON_INDEX64=ON";

// run(Index{}) with the index type for n pixels.
template <class F>
decltype(auto) with_index(std::size_t n, F&& run) {
    if (n < std::numeric_limits<std::uint32_t>::max()) return run(std::uint32_t{});
#if PMT_PYTHON_INDEX64
    return run(std::uint64_t{});
#else
    throw std::invalid_argument(kNoIndex64);
#endif
}

// f(array) for an array of indices: uint32, or uint64 with PMT_PYTHON_INDEX64.
template <class F>
py::object with_index_array(const py::array& a, const char* what, F&& f) {
    const py::dtype dt = a.dtype();
    if (dt.is(py::dtype::of<std::uint32_t>()))
        return f(a.cast<py::array_t<std::uint32_t, py::array::c_style | py::array::forcecast>>());
    if (dt.is(py::dtype::of<std::uint64_t>())) {
#if PMT_PYTHON_INDEX64
        return f(a.cast<py::array_t<std::uint64_t, py::array::c_style | py::array::forcecast>>());
#else
        throw std::invalid_argument(kNoIndex64);
#endif
    }
    throw std::invalid_argument(std::string(what) + (PMT_PYTHON_INDEX64 ? " must be uint32 or uint64" : " must be uint32"));
}

// The criteria and the areas depend on Index alone, so that the filters'
// instances are shared by all pixel types of one width (a signed type runs
// as its unsigned type).
template <class Index>
struct AreaAtLeast {
    const Index* area;
    std::uint64_t lambda;
    bool operator()(Index v) const { return area[v] >= lambda; }
};

template <class Index>
struct Kept {
    const bool* kept;
    bool operator()(Index v) const { return kept[v]; }
};

template <class Index>
pmt::Buffer<Index> areas_of(std::span<const pmt::TreeEdge<Index>> edges) {
    pmt::Buffer<Index> areas(edges.size());
    pmt::leaffix<Index>(
        edges, std::span<Index>(areas), [](Index) { return Index{1}; },
        [](Index a, Index b) { return static_cast<Index>(a + b); });
    return areas;
}

// The image's shape (x fastest) from a 2D or 3D C-order array.
pmt::Shape shape_of(const py::buffer_info& info) {
    if (info.ndim != 2 && info.ndim != 3) throw std::invalid_argument("image must be 2D or 3D");
    pmt::Shape s;
    for (py::ssize_t d = 0; d < info.ndim; ++d) {
        const py::ssize_t extent = info.shape[static_cast<std::size_t>(info.ndim - 1 - d)];
        if (extent < 1 || extent > std::numeric_limits<int>::max()) throw std::invalid_argument("bad image extent");
        s.size[static_cast<std::size_t>(d)] = static_cast<int>(extent);
    }
    return s;
}

// The threads to use: 0 for all.
std::size_t thread_count(std::size_t threads) {
    return threads == 0 ? pmt::numa::available_threads() : threads;
}

pmt::Connectivity connectivity_of(py::object c, bool is_3d) {
    const int value = c.is_none() ? (is_3d ? 6 : 4) : c.cast<int>();
    if (!is_3d && value == 4) return pmt::Connectivity::C4;
    if (!is_3d && value == 8) return pmt::Connectivity::C8;
    if (is_3d && value == 6) return pmt::Connectivity::C6;
    if (is_3d && value == 26) return pmt::Connectivity::C26;
    throw std::invalid_argument(is_3d ? "3D connectivity must be 6 or 26" : "2D connectivity must be 4 or 8");
}

// A view of the array's pixels (no copy); the array outlives every use.
template <class T>
pmt::ImageView<T> view_of(const py::array_t<T, py::array::c_style | py::array::forcecast>& a) {
    const py::buffer_info info = a.request();
    return {shape_of(info), static_cast<const T*>(info.ptr)};
}

std::vector<py::ssize_t> shape_vector(const py::buffer_info& info) {
    return std::vector<py::ssize_t>(info.shape.begin(), info.shape.end());
}

template <class T>
py::array maxtree_typed(const py::array_t<T, py::array::c_style | py::array::forcecast>& a, py::object c,
                        std::size_t threads) {
    const py::buffer_info info = a.request();
    const pmt::ImageView<T> image = view_of(a);
    const pmt::Connectivity conn = connectivity_of(c, image.shape.is_3d());
    const auto run = [&]<class Index>(Index) -> py::array {
        py::array_t<Index> out(shape_vector(info));
        Index* o = out.mutable_data();
        {
            py::gil_scoped_release release;
            pmt::numa::ThreadLimit limit(thread_count(threads));
            const auto parent = pmt::maxtree<Index>(image, conn);
            std::copy(parent.begin(), parent.end(), o);
        }
        return out;
    };
    return with_index(image.size(), run);
}

template <class T>
py::object area_filter_typed(const py::array_t<T, py::array::c_style | py::array::forcecast>& a,
                             std::uint64_t area, py::object c, const std::string& rule, std::size_t threads,
                             bool want_timings) {
    if (area < 1) throw std::invalid_argument("area must be at least 1");
    if (rule != "direct" && rule != "subtractive") throw std::invalid_argument("rule must be direct or subtractive");
    const py::buffer_info info = a.request();
    const pmt::ImageView<T> image = view_of(a);
    const pmt::Connectivity conn = connectivity_of(c, image.shape.is_3d());
    py::array_t<T> out(shape_vector(info));
    const std::span<T> o(out.mutable_data(), image.size());
    std::vector<std::pair<std::string, double>> timings;  // in step order
    const auto run = [&]<class Index>(Index) {
        py::gil_scoped_release release;
        pmt::numa::ThreadLimit limit(thread_count(threads));
        const auto start = Clock::now();
        const auto tree = pmt::maxtree<Index>(image, conn);
        timings.emplace_back("maxtree", ms_since(start));
        const std::span<const Index> parent(tree.data(), tree.size());
        const std::span<const T> f(image.data(), image.size());
        const auto t0 = Clock::now();
        {
            // The areas (leaffix), then the direct rule (every pixel takes the
            // value of its nearest ancestor-or-self of area >= `area`) or the
            // subtractive rule (a node of area < `area` lowers its subtree by
            // its contrast).
            auto t1 = Clock::now();
            const auto sorted = pmt::sort_edges<Index>(parent);
            const std::span<const pmt::TreeEdge<Index>> edges(sorted.data(), sorted.size());
            const double sort_ms = ms_since(t1);
            t1 = Clock::now();
            const pmt::Buffer<Index> areas = areas_of<Index>(edges);
            const double area_ms = ms_since(t1);
            t1 = Clock::now();
            if (rule == "subtractive") {
                pmt::subtractive_filter<T, Index>(f, parent, edges, AreaAtLeast<Index>{areas.data(), area}, o);
            } else {
                const std::uint64_t lam = std::min<std::uint64_t>(area, parent.size());  // the root is kept
                pmt::direct_filter_increasing<T, Index>(f, edges, AreaAtLeast<Index>{areas.data(), lam}, o);
            }
            timings.insert(timings.end(), {{"edge_sort", sort_ms},
                                           {"area", area_ms},
                                           {rule == "subtractive" ? "subtract" : "propagate", ms_since(t1)}});
        }
        timings.emplace_back("filter", ms_since(t0));
    };
    with_index(image.size(), run);
    if (want_timings) {
        py::dict d;
        for (const auto& [step, ms] : timings) d[py::str(step)] = ms;
        return py::make_tuple(out, d);
    }
    return std::move(out);
}

template <class Index>
py::array sort_edges_typed(const py::array_t<Index, py::array::c_style | py::array::forcecast>& parents,
                           std::size_t threads) {
    const py::buffer_info info = parents.request();
    const auto n = static_cast<std::size_t>(info.size);
    const std::span<const Index> parent(static_cast<const Index*>(info.ptr), n);
    for (std::size_t v = 0; v < n; ++v)
        if (parent[v] >= n) throw std::invalid_argument("sort_edges: a parent is out of range");
    py::array_t<Index> out(std::vector<py::ssize_t>{static_cast<py::ssize_t>(n), 2});
    Index* o = out.mutable_data();
    {
        py::gil_scoped_release release;
        pmt::numa::ThreadLimit limit(thread_count(threads));
        const auto sorted = pmt::sort_edges<Index>(parent);
        static_assert(sizeof(pmt::TreeEdge<Index>) == 2 * sizeof(Index));
        std::copy_n(reinterpret_cast<const Index*>(sorted.data()), 2 * n, o);
    }
    return out;
}

template <class T, class Index>
py::array direct_filter_typed(const py::array_t<T, py::array::c_style | py::array::forcecast>& image,
                              const py::array_t<Index, py::array::c_style | py::array::forcecast>& edge_array,
                              const py::array_t<bool, py::array::c_style | py::array::forcecast>& kept_array,
                              std::size_t threads, bool increasing) {
    const py::buffer_info info = image.request();
    const auto n = static_cast<std::size_t>(info.size);
    const py::buffer_info e = edge_array.request();
    if (e.ndim != 2 || e.shape[1] != 2 || static_cast<std::size_t>(e.shape[0]) != n)
        throw std::invalid_argument("edges must be sort_edges' (n, 2) array for this image");
    if (static_cast<std::size_t>(kept_array.size()) != n) throw std::invalid_argument("kept must have one entry per node");
    static_assert(sizeof(pmt::TreeEdge<Index>) == 2 * sizeof(Index));
    const std::span<const pmt::TreeEdge<Index>> edges(static_cast<const pmt::TreeEdge<Index>*>(e.ptr), n);
    for (const auto& edge : edges)
        if (edge.a >= n || edge.b >= n) throw std::invalid_argument("edges: a node is out of range");
    const T* f = image.data();
    const bool* k = kept_array.data();
    py::array_t<T> out(shape_vector(info));
    const std::span<T> o(out.mutable_data(), n);
    {
        py::gil_scoped_release release;
        pmt::numa::ThreadLimit limit(thread_count(threads));
        const Kept<Index> kept{k};
        if (increasing) pmt::direct_filter_increasing<T, Index>(std::span<const T>(f, n), edges, kept, o);
        else pmt::direct_filter<T, Index>(std::span<const T>(f, n), edges, kept, o);
    }
    return std::move(out);
}

template <class T, class Index>
py::array subtractive_filter_typed(const py::array_t<T, py::array::c_style | py::array::forcecast>& image,
                                   const py::array_t<Index, py::array::c_style | py::array::forcecast>& edge_array,
                                   const py::array_t<bool, py::array::c_style | py::array::forcecast>& kept_array,
                                   std::size_t threads) {
    const py::buffer_info info = image.request();
    const auto n = static_cast<std::size_t>(info.size);
    const py::buffer_info e = edge_array.request();
    if (e.ndim != 2 || e.shape[1] != 2 || static_cast<std::size_t>(e.shape[0]) != n)
        throw std::invalid_argument("edges must be sort_edges' (n, 2) array for this image");
    if (static_cast<std::size_t>(kept_array.size()) != n) throw std::invalid_argument("kept must have one entry per node");
    static_assert(sizeof(pmt::TreeEdge<Index>) == 2 * sizeof(Index));
    const std::span<const pmt::TreeEdge<Index>> edges(static_cast<const pmt::TreeEdge<Index>*>(e.ptr), n);
    for (const auto& edge : edges)
        if (edge.a >= n || edge.b >= n) throw std::invalid_argument("edges: a node is out of range");
    const bool* k = kept_array.data();
    py::array_t<T> out(shape_vector(info));
    {
        py::gil_scoped_release release;
        pmt::numa::ThreadLimit limit(thread_count(threads));
        const auto topology = pmt::numa::Topology::system();
        pmt::Buffer<Index> parent(n);  // from the edges: one per node
        Index* par = parent.data();
        topology->for_ranges(n, [&](std::size_t b, std::size_t end) {
            for (std::size_t i = b; i < end; ++i) par[edges[i].b] = edges[i].a;
        });
        pmt::subtractive_filter<T, Index>(
            std::span<const T>(image.data(), n), std::span<const Index>(par, n), edges,
            Kept<Index>{k}, std::span<T>(out.mutable_data(), n), topology);
    }
    return std::move(out);
}

// Calls f.template operator()<T>() for the array's dtype.
template <class F>
py::object dispatch(const py::array& a, F&& f) {
    const py::dtype dt = a.dtype();
    if (dt.is(py::dtype::of<std::uint8_t>())) return f(std::uint8_t{});
    if (dt.is(py::dtype::of<std::uint16_t>())) return f(std::uint16_t{});
    if (dt.is(py::dtype::of<std::uint32_t>())) return f(std::uint32_t{});
    if (dt.is(py::dtype::of<std::uint64_t>())) return f(std::uint64_t{});
    if (dt.is(py::dtype::of<std::int8_t>())) return f(std::int8_t{});
    if (dt.is(py::dtype::of<std::int16_t>())) return f(std::int16_t{});
    if (dt.is(py::dtype::of<std::int32_t>())) return f(std::int32_t{});
    if (dt.is(py::dtype::of<std::int64_t>())) return f(std::int64_t{});
    if (dt.is(py::dtype::of<float>())) return f(float{});
    if (dt.is(py::dtype::of<double>())) return f(double{});
    throw std::invalid_argument("dtype must be uint8, uint16, uint32, uint64, int8, int16, int32, int64, float32 or float64");
}

}  // namespace

PYBIND11_MODULE(pypmt, m) {
    m.doc() = "Parallel max-trees and area filters (pmt)";
    // Python's main thread keeps its CPUs between calls (threads it starts
    // later inherit them); it is pinned only while a loop runs.
    pmt::ThreadPool::instance().set_keep_caller_pinned(false);
    m.def(
        "maxtree",
        [](const py::array& image, py::object connectivity, std::size_t threads) {
            return dispatch(image, [&]<class T>(T) -> py::object {
                return maxtree_typed<T>(image.cast<py::array_t<T, py::array::c_style | py::array::forcecast>>(),
                                        connectivity, threads);
            });
        },
        py::arg("image"), py::arg("connectivity") = py::none(), py::arg("threads") = 0,
        "Injective max-tree of a 2D or 3D image: the parent of every pixel (flat C-order indices).");
    m.def(
        "area_filter",
        [](const py::array& image, std::uint64_t area, py::object connectivity, const std::string& rule,
           std::size_t threads, bool timings) {
            return dispatch(image, [&]<class T>(T) -> py::object {
                return area_filter_typed<T>(image.cast<py::array_t<T, py::array::c_style | py::array::forcecast>>(),
                                            area, connectivity, rule, threads, timings);
            });
        },
        py::arg("image"), py::arg("area"), py::arg("connectivity") = py::none(), py::arg("rule") = "direct",
        py::arg("threads") = 0, py::arg("timings") = false,
        "Area filter of a 2D or 3D image: rule 'direct' (area opening) or 'subtractive'.");
    m.def(
        "sort_edges",
        [](const py::array& parents, std::size_t threads) {
            return with_index_array(parents, "parents", [&](const auto& p) -> py::object {
                return sort_edges_typed(p, threads);
            });
        },
        py::arg("parents"), py::arg("threads") = 0,
        "Edges (parent, child) sorted by parent, one per node: the input of the tree scans.");
    const auto direct = [](bool increasing) {
        return [increasing](const py::array& image, const py::array& edges, const py::array& kept,
                            std::size_t threads) {
            return dispatch(image, [&]<class T>(T) -> py::object {
                const auto img = image.cast<py::array_t<T, py::array::c_style | py::array::forcecast>>();
                const auto flags = kept.cast<py::array_t<bool, py::array::c_style | py::array::forcecast>>();
                return with_index_array(edges, "edges", [&](const auto& e) -> py::object {
                    return direct_filter_typed<T>(img, e, flags, threads, increasing);
                });
            });
        };
    };
    m.def("direct_filter", direct(false), py::arg("image"), py::arg("edges"), py::arg("kept"), py::arg("threads") = 0,
          "Direct filter: every pixel takes the value of its nearest kept ancestor-or-self (kept true at the roots; "
          "else the lowest value).");
    m.def("direct_filter_increasing", direct(true), py::arg("image"), py::arg("edges"), py::arg("kept"),
          py::arg("threads") = 0,
          "Direct filter for an increasing kept (true at a node's parent whenever true at the node): faster; "
          "wrong if kept is not increasing.");
    m.def(
        "subtractive_filter",
        [](const py::array& image, const py::array& edges, const py::array& kept, std::size_t threads) {
            return dispatch(image, [&]<class T>(T) -> py::object {
                const auto img = image.cast<py::array_t<T, py::array::c_style | py::array::forcecast>>();
                const auto flags = kept.cast<py::array_t<bool, py::array::c_style | py::array::forcecast>>();
                return with_index_array(edges, "edges", [&](const auto& e) -> py::object {
                    return subtractive_filter_typed<T>(img, e, flags, threads);
                });
            });
        },
        py::arg("image"), py::arg("edges"), py::arg("kept"), py::arg("threads") = 0,
        "Subtractive filter: every node that is not kept (roots are) lowers its subtree by its contrast to its "
        "parent; any criterion.");
    m.def("available_threads", &pmt::numa::available_threads, "Threads of the thread pool.");
    m.def("parallel_backend", &pmt::numa::parallel_backend, "What runs the parallel loops.");
}
