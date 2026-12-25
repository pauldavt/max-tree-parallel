# pmt

Parallel max-trees [[1]](#references) of 2D and 3D images, and attribute
filters, in C++20. The library scales to high and extreme dynamic range
images with 32- and 64-bit integers and floats. The work is split at (value,
position) quantiles, and graph bisection rounds separate the partitions
[[2]](#references). The [Implementation](#implementation) section describes
all steps.

<p align="center">
  <img src="docs/shape_filter_3d.png" width="700"
       alt="A shape filter on a noisy 3D volume: the input, then the tubes, sheets and blobs it keeps"><br>
  <em>A shape filter on a noisy 3D volume: tubes, sheets and blobs, classified
  by a user-defined attribute, the size and covariance of each component.</em>
</p>

The library supports 4- and 8-connectivity in 2D, 6- and 26-connectivity in
3D, integer and floating-point values without NaN, and 32- or 64-bit pixel
indices. The method targets 32- and 64-bit values and is fast on 8-bit
images too, as the [Benchmarks](#benchmarks) show.

## Dependencies

- **CMake** and a C++20 compiler.
- **OpenCV**, optional, for the apps: `libopencv-dev` or
  `brew install opencv`.
- **pybind11** and **NumPy**, optional, for the Python module:
  `pip install pybind11 numpy`.

## Build

```bash
cmake -S . -B build                       # Release (default)
cmake --build build -j
ctest --test-dir build -L quick --output-on-failure   # small cases: finds most bugs
ctest --test-dir build -L full --output-on-failure    # everything
```

A Debug build, with `-DCMAKE_BUILD_TYPE=Debug` in its own directory such as
`build-debug`, keeps asserts and adds `-g`. Both build types are optimized
the same way: `-O3`, or `/O2` on MSVC, and `-march=native` with `PMT_NATIVE`.

Options, with their defaults as the top-level project:

- `PMT_NATIVE=ON` for `-march=native`
- `PMT_BUILD_TESTS=ON` for the tests
- `PMT_BUILD_APPS=ON` for the apps, if OpenCV is found
- `PMT_BUILD_BENCHMARKS=OFF` for the benchmarks
- `PMT_BUILD_PYTHON=ON` for `pypmt`, if pybind11 is found
- `PMT_PYTHON_INDEX64=OFF` for 64-bit indices in `pypmt`

Options stay in the CMake cache, so each configuration needs its own build
directory.

## Use from C++

The library is header-only. Add it with
`add_subdirectory(max-tree-parallel)`, or install it with
`cmake --install build --prefix <dir>` and use `find_package(pmt)`. Then add
`target_link_libraries(<your target> PRIVATE pmt::pmt)`, which sets the
include path, C++20 and threads. As a subdirectory, pmt builds only the
library and keeps your build types and flags.

Area opening example:

```cpp
#include "pmt/attributes.hpp"
#include "pmt/filters.hpp"
#include "pmt/maxtree.hpp"

using Index = std::uint32_t;  // pixel indices and counts
using Value = float;          // pixel values

// pixels and out: width * height values, row by row, owned by the caller.
// out must not overlap pixels.
void area_opening(const Value* pixels, Value* out, int width, int height,
                  Index lambda) {
    // 1. The max-tree, read from the pixels in place: one node per pixel,
    //    parent[x] (a root is its own parent). No node has more children
    //    than the connectivity has neighbours (4 here).
    const pmt::ImageView<Value> image{pmt::Shape{{width, height, 1}}, pixels};
    const auto parent = pmt::maxtree<Index>(image, pmt::Connectivity::C4);
    const std::size_t n = image.size();

    // 2. Its edges, sorted by parent: shared by the scans.
    const auto edges = pmt::sort_edges<Index>(parent);

    // 3. The area of every node (a leaffix).
    pmt::Buffer<Index> area(n);  // a std::vector without zeroing
    pmt::leaffix<Index>(
        std::span(edges.data(), n), std::span(area),
        [](Index) { return Index{1}; },           // w(x): one pixel
        [](Index a, Index b) { return a + b; });  // oplus: two disjoint sets

    // 4. The direct filter: every pixel takes the value of its nearest
    //    ancestor-or-self of area >= lambda (a rootfix).
    pmt::direct_filter_increasing<Value, Index>(
        std::span(pixels, n), std::span(edges.data(), n),
        [&](Index x) { return area[x] >= lambda; },
        std::span(out, n));
}
```

- The direct filter, `direct_filter(f, edges, m, out)`, is a rootfix with
  `max` and `w(x) = f(x)` if `m(x)`, else the lowest value. Every node takes
  the value of its nearest ancestor-or-self that meets `m`.
- Its faster form, `direct_filter_increasing(f, edges, m, out)`, is for an
  increasing `m`, one that holds at a node's parent whenever it holds at the
  node, as `area >= lambda` does. It contracts only the nodes that fail `m`.
- The subtractive filter, `subtractive_filter(f, parent, edges, m, out)`, is
  a rootfix with `+` and `w(x) = f(x) - f(parent(x))` if `m(x)`, else 0. At
  a root, `w` is `f`. Every node that fails `m` lowers its subtree by its
  contrast.

An image view, `pmt::ImageView`, works on pixels owned anywhere, such as a
`std::vector` or a `cv::Mat`. The function `pmt::maxtree` also takes a
`pmt::Image`, which owns its pixels.

### Programs

```bash
./build/area_filter <input image> <output image> <lambda> [4|8|6|26] [threads = all] [direct|subtractive = direct]
```

The app `area_filter` reads a 2D image or a 3D volume in any format OpenCV
reads, such as PNG, TIFF or PFM. The pixels can be 8- or 16-bit integers,
32-bit signed integers or 32- or 64-bit floats, and with OpenCV 5 also 32-bit
unsigned and 64-bit integers. Colour is converted to grey. The app builds the
max-tree and applies the area filter, with lambda in pixels, or voxels in 3D.
The result is written in the input's type and file format, and the output's
extension is replaced with the input's. A multi-page TIFF is read as a 3D
volume, one slice of the same size and type per page, and written back the same
way. The connectivity is 4 or 8 in 2D and 6 or 26 in 3D, by default 4 and 6.

```bash
./build/volume_filter_example [output.png|output.tif = volume_filter.png] [volume = 200] [threads = all]
```

The app `volume_filter_example` filters a synthetic 2D float32 image of 1
megapixel, Gaussian blobs on noise, with the direct volume filter in C++. A
leaffix computes the volume, and `direct_filter_increasing` filters. The app
writes the input, the output and their difference side by side, as an 8-bit
PNG by default or as float32 values with `.tif`.

## Python

```bash
pip install pybind11 numpy
cmake -S . -B build    # builds pypmt if it finds Python and pybind11
cmake --build build -j --target pypmt
```

The module `pypmt` takes 2D or 3D NumPy images of uint8/16/32/64,
int8/16/32/64 or float32/64:

- An area filter in one call is `area_filter(image, area, rule="direct")`.
- For other attributes, these filter by a mask `kept`, one bool per node, the
  criterion `m` of the C++ filters computed for every node:
  - `direct_filter(image, edges, kept)`, with kept true at the roots
  - `direct_filter_increasing(image, edges, kept)`, faster, for an increasing
    mask such as `volume >= 20`
  - `subtractive_filter(image, edges, kept)`, for any mask

The module `pmt_jit` compiles a user-defined attribute, a statistic of each
node's component, around pmt's parallel leaffix and caches the library in
`~/.cache/pmt_jit`. The attribute is a C++ struct with two functions: `w`
gives the attribute of one pixel, and the associative `oplus(a, b)` combines
two disjoint sets. In `oplus`, `a` is always the set nearer the root, so in
the example below `a.level` is the smaller level. The function need not be
commutative, but must give the same result for any order of a node's
children. A volume filter:

```python
import sys; sys.path.insert(0, "build")
import numpy as np, pypmt, pmt_jit as jit

volume = jit.compile("""
// Index (std::uint32_t) and Value (the image's type) are defined. Fields
// are scalars or std::array of one (a column of k values in the result).
struct Attribute {
    Index area;
    Value level;   // the smallest value
    float volume;  // sum of (f - level)

    // w's parameters, by name, any subset in any order:
    //   Index col, row, slice      the pixel's coordinates (x, y, z)
    //   Index index                its flat index, C order
    //   Value f                    its value in the image
    //   Value par_f                its parent's value
    //   float name                 (any other name) its value in an array
    //                              passed to leaffix as name=...
    //   std::array<float, k> name  its k values, in an array of shape
    //                              image.shape + (k,), such as an RGB image
    static Attribute w(Value f) { return {1, f, 0.0f}; }

    // a is nearer the root: a.level <= b.level, the level of both.
    static Attribute oplus(const Attribute& a, const Attribute& b) {
        return {a.area + b.area, a.level,
                a.volume + b.volume + float(b.area) * (b.level - a.level)};
    }
};
""")

image = np.random.default_rng(0).random((512, 512), dtype=np.float32)

# 1. The max-tree: one node per pixel, its parent (a root is its own parent).
#    No node has more children than the connectivity has neighbours (4 here).
parents = pypmt.maxtree(image)

# 2. Its edges, sorted by parent: shared by the scans.
edges = pypmt.sort_edges(parents)

# 3. The attribute of every node (a leaffix), one row per node.
attr = volume.leaffix(edges, image=image)

# 4. The direct filter: every pixel takes the value of its nearest
#    ancestor-or-self of volume >= 20 (volume is increasing).
filtered = pypmt.direct_filter_increasing(image, edges, attr["volume"] >= 20)
```

Compiled attributes need fewer than 2^32 pixels, and `pmt_jit` needs GCC or
Clang. The first call for each image type compiles the library, which takes
a few seconds.

### Scripts

The script `python/volume_filter_example.py` runs the volume filter above on
Gaussian blobs instead of noise, with a volume of at least 200, and shows the
input, the output and their difference side by side. The script needs
matplotlib.

The script `python/shape_filter_3d_example.py` is the 3D shape filter in the
picture at the top. The script needs PyVista and matplotlib.

## Implementation

The pipeline has five steps:

1. **Tiles**, in `pmt/tile/`. To reduce the number of edges for the later
   graph steps, the image is cut into tiles of fewer than 2^16 pixels, so
   pixel indices within a tile fit in 16 bits. The tiles' max-trees are built
   in parallel, each by flooding [[1]](#references) with a priority queue
   [[3]](#references). The queue is a fast trie with about 1 bit per pixel
   rank, the pixel's position in the tile's sort order, so the queue stays in
   cache.
2. **Partition**, in `pmt/partition/`. Only the tiles' boundary trees remain,
   the pixels next to other tiles and their ancestors, with the edges between
   tiles. With 8- or 26-connectivity, not all edges between tiles are
   needed. This graph is split into k partitions, by default one per thread,
   with k - 1 (value, position) quantiles as the bounds. Bisection rounds then
   separate the partitions: nodes whose parent lies in another partition get
   that parent, so the partitions can be solved independently.
3. **Partition max-trees**, in `pmt/part_trees/`. The partitions are processed
   in parallel, each one's max-tree on one thread. The edges join neighbouring
   pixels and are sorted by the value of their lower pixel. In the injective
   max-tree every pixel is the lowest pixel of exactly one component, so a
   pixel stands for that component, and the component of an edge's lower
   pixel becomes the parent. Pixel sets are merged by union-find along the
   edges from the highest value down [[4]](#references). The union-find uses
   union by rank [[6]](#references) and keeps each set's lowest node
   [[5]](#references). Together the partition max-trees form the max-tree of
   the whole image, built by `image_maxtree`. The result is the injective
   max-tree of an order by value, with equal values in any order, so no pixel
   has more children than neighbours, a bound the attribute scans rely on.
4. **Attributes**, in `pmt/attribute/`. Leaffix scans, such as area, and
   rootfix scans, such as depth and the filters below, compute an attribute
   of every node. Both scans run in parallel from the edges sorted by parent,
   by tree contraction [[7]](#references) with list ranking
   [[8]](#references) along chains of unary nodes.
5. **Filters**, in `pmt/filter/`. The direct filter, its faster form for
   increasing criteria, and the subtractive filter. With the area attribute,
   the direct filter is the area opening.

### Layout

- The header-only library, the CMake target `pmt::pmt`, is in `include/pmt/`, with the public headers, one folder per stage, `common/`, and `parallel/` for the thread pool and NUMA support
- The apps `area_filter` and `volume_filter_example`, which need OpenCV, are in `apps/`
- The pybind11 module `pypmt`, `pmt_jit` for user-defined attributes, and the volume filter and 3D shape filter examples are in `python/`
- The README's pictures are in `docs/`
- The CTest tests are in `tests/`, with references, checks and test images in `tests/support/`
- The benchmarks and the comparison with Higra and scikit-image are in `bench/`
- The CI, which runs the quick tests in Release and Debug on Linux, Windows and macOS, warnings as errors, is in `.github/workflows/`

The top comment of each stage's main header describes its algorithm:
`tile/tile_maxtree.hpp`, `partition/partition.hpp` and
`part_trees/part_maxtrees.hpp`.

### NUMA

By default, all parallel loops run on `pmt::ThreadPool`, through the
`numa::Executor` interface of a `numa::Topology`. On Linux its threads are
pinned and spread over the NUMA nodes, L3 caches and cores read from /sys.
Elsewhere they are not pinned and form one node.

Other thread pools, such as `std::execution::par`, OpenMP or TBB, plug in as
a `numa::Executor`, whose one function must return once all work is done,
and may be called from inside the work. The factory
`numa::Topology::custom(executor, num_threads)` makes a topology of one node
for them, with the work split for that many threads. Every function takes it
as its topology argument. For one thread, `numa::Topology::serial()` runs
everything on the calling thread. With the pool's work stealing within each
node, the default is usually faster on machines with several NUMA nodes.

## Benchmarks

The script `bench/maxtree_compare.py` times the max-tree construction of
`pypmt` on all threads and of Higra and scikit-image, which are sequential
and run on one thread. The images are float32 and uint8 power-law noise up
to 64 megapixels. The script prints the libraries' versions, plots the
throughput, needs `pypmt` in `build` and skips a library once a run takes
over 20 s:

```bash
pip install numpy matplotlib higra scikit-image
```

```bash
python bench/maxtree_compare.py --build build --out results
```

The noise has β = 2, close to the 1/f^β power spectra of natural images. Both
image types have bright and dark regions of all sizes, nested in each other,
so the max-tree of the noise has components of all sizes. On an AMD Ryzen 7
7800X3D with 8 cores and 16 threads, with Higra 0.6.13 and scikit-image
0.26.0:

<p align="center">
  <img src="docs/maxtree_compare_7800x3d.png" width="700"
       alt="Max-tree construction throughput on float32 and uint8 power-law noise from 4K to 64M pixels: this library on 16 threads about 100 to 150 million pixels per second from 512K pixels on for both types, Higra falling from 10 to about 2, scikit-image falling to 0.2 (float32, 8M pixels) and 0.04 (uint8, 2M pixels) until it was stopped">
</p>

The largest speed-ups over Higra are 70× for float32 and 67× for uint8. Over
scikit-image they are 770× and 4,400×, at its largest sizes of 8M and 2M
pixels. Performance was measured on Linux x86-64 machines only.

The C++ benchmarks need a Release build with `-DPMT_BUILD_BENCHMARKS=ON`.
Each one prints the parallel backend and the NUMA layout. All arguments are
optional:

- `maxtree_demo` [threads]: tile and whole-image max-trees of 4-megapixel noise, checked against references
- `maxtree_bench` [log2 pixels] [reps] [threads] [u16 u32 f32] [2d4 2d8 3d6 3d26] [verify]: the whole pipeline step by step, then the tree scans
- `scan_bench` [log2 pixels = 28] [reps = 3] [threads] [u32|float]: `sort_edges`, `leaffix`, `rootfix` on a large tree, with peak memory and huge-page use
- `attribute_bench` [log2 pixels] [reps] [threads] [u16|float]: area and depth, sequential against parallel
- `filter_bench` [log2 pixels = 22] [reps = 7] [threads]: the direct area filter through the generic `rootfix`, `direct_filter` and `direct_filter_increasing`, all with the same w and max and so the same result
- `quantile_bench` [log2 pixels] [reps] [threads] [images]: quantile bounds, histogram against sampling
- `select_bench` [log2 items] [reps] [workload|all]: `Blocks` filtering against alternatives

## References

1. P. Salembier, A. Oliveras and L. Garrido, "Antiextensive connected
   operators for image and sequence processing", *IEEE Transactions on Image
   Processing* 7(4), pp. 555–570, 1998.
   [doi:10.1109/83.663500](https://doi.org/10.1109/83.663500)
2. P. Teeninga, *Parallel Max-Tree Construction in Polylogarithmic Expected
   Time*, master's thesis, University of Groningen, 2024.
   [fse.studenttheses.ub.rug.nl/32936](https://fse.studenttheses.ub.rug.nl/32936)
3. M. H. F. Wilkinson, "A fast component-tree algorithm for high
   dynamic-range images and second generation connectivity", *Proc. IEEE
   ICIP 2011*, pp. 1021–1024.
   [doi:10.1109/ICIP.2011.6115597](https://doi.org/10.1109/ICIP.2011.6115597)
4. C. Berger, T. Géraud, R. Levillain, N. Widynski, A. Baillard and E.
   Bertin, "Effective component tree computation with application to pattern
   recognition in astronomical imaging", *Proc. IEEE ICIP 2007*, vol. 4, pp.
   41–44. [doi:10.1109/ICIP.2007.4379949](https://doi.org/10.1109/ICIP.2007.4379949)
5. L. Najman and M. Couprie, "Building the component tree in quasi-linear
   time", *IEEE Transactions on Image Processing* 15(11), pp. 3531–3539,
   2006. [doi:10.1109/TIP.2006.877518](https://doi.org/10.1109/TIP.2006.877518)
6. R. E. Tarjan, "Efficiency of a good but not linear set union algorithm",
   *Journal of the ACM* 22(2), pp. 215–225, 1975.
   [doi:10.1145/321879.321884](https://doi.org/10.1145/321879.321884)
7. G. L. Miller and J. H. Reif, "Parallel tree contraction and its
   application", *Proc. 26th IEEE Symposium on Foundations of Computer
   Science (FOCS)*, pp. 478–489, 1985.
   [doi:10.1109/SFCS.1985.43](https://doi.org/10.1109/SFCS.1985.43)
8. M. Reid-Miller, "List ranking and list scan on the CRAY C90", *Journal of
   Computer and System Sciences* 53(3), pp. 344–356, 1996.
   [doi:10.1006/jcss.1996.0074](https://doi.org/10.1006/jcss.1996.0074)

## AI disclosure

Rewritten by Claude from the original code, together with the author.

## License

MIT, see [LICENSE](LICENSE).
