# AGENTS.md

Notes for coding agents working in this repository. See README.md for what
the project does, how to build it and the benchmarks.

## Where things are

Everything is header-only under `include/pmt/` (target `pmt::pmt`, include
root `include/`, every include `"pmt/..."`). Public entry points:
`maxtree.hpp` (`pmt::maxtree`: tiles, partition, part max-trees in one call),
`attributes.hpp`, `filters.hpp`, `image.hpp`.

`parallel/`:
- `blocks.hpp`: `Blocks<T>`: an array split into blocks of 8192 (by default),
  grouped into partitions (one index of a parallel loop each). `parallel_for`,
  `parallel_for_blocks`, `select` (filters in place; the merging happens in the
  next `select`), `select_positions`. Invariants: every block starts at its
  own slot of `block_size` elements; partitions never cross a NUMA node.
- `select_move_blocks.hpp`: `SelectMoveBlocks`, `Blocks` whose
  `iterate(f, compact)` removes, keeps or moves each item (to the contiguous
  array `compact`), order kept.
- `thread_pool.hpp`: `ThreadPool`, which runs every parallel loop: on Linux
  pinned threads (topology from /sys, futex sleep), elsewhere unpinned on
  one node (`PMT_POOL_LINUX=0` builds that path on Linux too); stealing
  within a core, an L3 cache, a node, then across nodes
  (`PMT_CROSS_NODE_STEALING=0` turns the last off). A loop inside a loop runs
  on the calling thread.
- `numa.hpp`: `Executor` (`PoolExecutor`, `SerialExecutor`), `Topology`
  (`system()` = `pool()`, `virtual_nodes(n)`: groups of the pool's threads,
  `serial()`: the calling thread alone, `custom(executor, num_threads)`: one
  node on the caller's `Executor`, tested by `test_executor`; `split`, `parallel_for`,
  `for_ranges`), `ThreadLimit`, `available_threads()`, `parallel_backend()`.

The max-tree code, one folder per stage:
- `common/`: `Image` (owns its pixels) and `ImageView` (pixels owned
  elsewhere: what the max-tree code takes; only `pmt::maxtree` also takes
  a `const Image&`, other callers pass `image.view()`), `pixel_code_t` and
  `detail::PixelView` (signed pixels read as the unsigned type of their width,
  sign bit flipped: the tile, partition and part-tree code and the filters
  are built once per width, and `TileMaxTree` and `PartitionedGraph` hold
  `pixel_code_t` values), connectivity, `Buffer` (no zeroing; huge pages from 2
  MiB), `sort_key`, `radix_sort` (sequential; `radix_sort_fixed`),
  `parallel_radix_sort` (the one parallel sort), `random` (counter-based),
  `PMT_RESTRICT`, prefetch.
- `tile/`: `tiling`, tile sort, `compute_maxtree` (`tile_maxtree.hpp`, flooding
  with a bitset rank queue; injective trees only), `compute_tile_maxtrees`
  (`tile_maxtrees.hpp`).
- `partition/`: `partition_graph` (`partition.hpp`; the quantile method is a
  template parameter, `Histogram` by default, so `pmt::maxtree` builds only
  that one), steps in `boundary`, `bounds` + `quantiles`, `assign` +
  `bisection`, `gather`; shared state in `context.hpp`, output in `graph.hpp`.
- `part_trees/`: `part_maxtrees`, `image_maxtree` (`part_maxtrees.hpp`),
  `edge_sort`, `union_by_rank`.
- `attribute/`: `sort_edges` (`edges.hpp`), `TreeContraction`
  (`contraction.hpp`, shared by all scans), `leaffix`, `rootfix`,
  `rootfix_direct` / `rootfix_direct_increasing` (`rootfix_direct.hpp`: the
  direct filter's rootfix; only the unkept nodes are contracted),
  `rounds.hpp` (per-round hash).
- `filter/`: `direct_filter` (any criterion, true at the roots) and
  `direct_filter_increasing` (an increasing criterion), on `rootfix_direct` /
  `rootfix_direct_increasing`; `subtractive_filter` (any criterion, rootfix
  with +). The app, pypmt and `filter_bench` compute the areas and call them.

`python/`: `pypmt.cpp`, the pybind11 module (`maxtree`, `sort_edges`,
`area_filter`, and the three filters of `filter/` with a kept mask; CMake
option `PMT_BUILD_PYTHON`, on by default, skipped without Python and pybind11;
32-bit indices unless `PMT_PYTHON_INDEX64`; the criteria are functors of
`Index` alone, so that all pixel types of one width share the filters);
`pmt_jit.py.in`, configured into the build directory as `pmt_jit.py`
(user-defined leaffix attributes: a C++ `struct Attribute` with static `w`
and `oplus`, its fields (scalars or `std::array` of one) and `w`'s
parameters (the pixel inputs, and per-pixel arrays passed to `leaffix` by
keyword under any other name) parsed in Python; one library per image
type, 32-bit indices; compiled at run time, cached, called through ctypes; its
library has its own `ThreadPool`); `volume_filter_example.py` (the README's
volume filter, shown with matplotlib); `shape_filter_3d_example.py` (tubes,
sheets and blobs of a synthetic 3D volume: moments by leaffix, one
subtractive filter per class; shown with PyVista). Both Python libraries call
`set_keep_caller_pinned(false)`, so Python's main thread is pinned only
during loops.

`tests/support/` (target `pmt_testing`, include root `tests/`): noise images,
the union-find reference max-tree (injective, equal values by index),
`check_maxtree` / `node_tree`, and the sequential `leaffix` / `rootfix`
references. The tests use injective max-trees of 2D and 3D images, and the
forests left when such a max-tree is cut at a threshold.

## Invariants and design rules

- `pmt::maxtree` must return the injective max-tree of some order by value
  (equal values in any order): no pixel has more children than the
  connectivity has neighbours. Every change to the tile trees, the partition or the part
  max-trees must keep this, optimizations included; `test_partition` checks
  the bound. The part max-trees link pixels of equal value in any order and
  keep it because `union_edge` links the merged set's lowest node under the
  edge's pixel `a` (not under the other set's lowest node), so every child's
  subtree touches its parent through one of the parent's neighbours.
- Every quantile method must give balanced parts for any image (constant
  images, few values, long runs), every value type and every index type. Keys
  are `QuantileKey` (value's `sort_key`, index), distinct for every node.
  The tests check the balance.
- Sorted edges (`sort_edges`) hold one edge per node, a root's self-loop
  included: the self-loop marks the root, so the scans need no parents.
- `plus(a, b)` (oplus) always gets the part nearer the root as `a`: in
  `leaffix` a node's partial attribute and one of its descendants', in
  `rootfix` the path above and the part below. So on a max-tree, for the
  volume attribute, `std::min(a.level, b.level) == a.level` (and an oplus may
  rely on it). Both need `plus` associative; `leaffix`'s need not be
  commutative, only give the same result for any order of a node's
  children (`rootfix` fixes the order). `test_attribute` checks the operand
  order; keep it in every change to the scans.
- `direct_filter`'s criterion should hold at the roots (a pixel with no
  kept ancestor-or-self gets the lowest value); for the area filter,
  `area >= min(lambda, n)` keeps the root.
- The contraction's `group_edges` includes or drops a parent's group of
  edges as a whole: its last edge makes the group's work item.
- `union_by_rank` packs a node into 64 bits: a part has fewer than 2^57 nodes.
  An image has fewer pixels than its `Index` type can count.
- No `thread_local` buffers for large data (a thread may steal another
  node's work); keep large scratch in workspaces (`PartWorkspace`,
  `ScanWorkspace`).
- Keep `radix_sort_fixed` as fast as hand-written sorts: check changes with an
  A/B test.
- Rejected alternatives: union-find for the tile max-trees (2-10x slower than
  flooding), write-combining in the per-part edge sort (2-3x slower on random
  keys).

## NUMA rules

- Run per-block work through `for_each_partition`; in the max-tree code, run
  per-tile and per-part work through `Topology::parallel_for` with the tile or
  part split.
- No page placement: pages land where the kernel puts them, on first touch.
  Work stays on its node's threads.
- Test multi-node paths with `numa::Topology::virtual_nodes(n)`.

## Conventions

- C++20, no compiler extensions except `PMT_RESTRICT` (empty where
  unsupported) and `PMT_NOINLINE` (`parallel/blocks.hpp`: keeps a hot loop
  out of its caller, `__declspec(noinline)` on MSVC, else
  `__attribute__((noinline))`).
- Warning-free with `-Wall -Wextra -Wpedantic` (`/W4` on MSVC).
- Build types: `Release` and `Debug` only (as the top-level project; added
  with `add_subdirectory`, pmt keeps the parent's build types and flags and
  builds only `pmt::pmt` unless its options are set), in `build` and `build-debug`
  (Python in `build` when needed); never commit build output.
- CI (`.github/workflows/ci.yml`) builds Release and Debug on Linux (GCC),
  Windows (MSVC) and macOS (Apple Clang), warnings as errors, and runs
  `ctest -L quick` on pushes to main and pull requests, except those that
  change only documentation (Markdown, `docs/`, `LICENSE`).
- Find bugs with `ctest -L quick` (small cases); run benchmarks only when
  asked to work on speed (`PMT_BUILD_BENCHMARKS=ON`, off by default).
- The library stays header-only (functions `inline` or templates). New code
  goes in its stage's folder, included as `"pmt/<folder>/<file>.hpp"`; every
  header compiles on its own.
- Code used only by tests or benchmarks goes in `tests/support/` or `bench/`,
  never in `include/`.
- New executables and their sources go in `CMakeLists.txt`; call
  `pmt_set_options(<target>)` on new targets.
- Tests use `CHECK`, not `assert()` (they also run in Release). Register new
  test executables with `pmt_add_test` under `PMT_BUILD_TESTS`; a test
  with a quick set reads `pmt::testing::quick` (`support/quick.hpp`).
- Keep README.md and this file up to date when changing what they describe.
- Benchmark results move by up to about 15% depending on the order things
  run in one process: treat small differences as noise.
