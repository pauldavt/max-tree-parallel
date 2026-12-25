"""Direct volume filter on a synthetic image: prints the time of each step and
shows the input, the output and their difference (or, without a window
backend for matplotlib, writes them to volume_filter.png).

Build pypmt first (see README.md, Python), then run from anywhere:
    python python/volume_filter_example.py
"""

import os
import sys
import time

sys.path.insert(0, os.environ.get("PYPMT_BUILD", os.path.join(os.path.dirname(__file__), "..", "build")))

import matplotlib.pyplot as plt
import numpy as np
import pmt_jit as jit
import pypmt

volume = jit.compile("""
struct Attribute {
    std::uint32_t area;
    float level;   // the smallest value
    float volume;  // sum of (value - level)

    static Attribute w(float f) { return {1, f, 0.0f}; }

    // a is nearer the root: a.level <= b.level, the level of both.
    static Attribute oplus(const Attribute& a, const Attribute& b) {
        return {a.area + b.area, a.level, a.volume + b.volume + float(b.area) * (b.level - a.level)};
    }
};
""")

# Bright Gaussian blobs of many sizes on a little noise.
rng = np.random.default_rng(0)
rows, cols = np.mgrid[:512, :512]
image = 0.2 * rng.random((512, 512))
for _ in range(80):
    row, col = rng.integers(0, 512, 2)
    radius, height = rng.uniform(2, 30), rng.uniform(0.5, 1)
    image += height * np.exp(-((rows - row) ** 2 + (cols - col) ** 2) / (2 * radius**2))
image = image.astype(np.float32)

start = time.perf_counter()
volume.build(image.dtype)  # compiles the attribute, or loads it from the cache
print(f"{'JIT:':10s} {(time.perf_counter() - start) * 1000:7.1f} ms (one-time, then cached)")

times = {}
start = time.perf_counter()

# 1. The max-tree: one node per pixel, its parent (a root is its own parent).
#    No node has more children than the connectivity has neighbours (4 here).
parents = pypmt.maxtree(image)
times["max-tree"] = time.perf_counter()

# 2. Its edges, sorted by parent: shared by the scans.
edges = pypmt.sort_edges(parents)
times["edge sort"] = time.perf_counter()

# 3. The volume of every node (a leaffix).
attr = volume.leaffix(edges, image=image)
times["volume"] = time.perf_counter()

# 4. The direct filter (volume is increasing): removes the blobs of small
#    volume and the noise.
filtered = pypmt.direct_filter_increasing(image, edges, attr["volume"] >= 200)
times["filter"] = time.perf_counter()

previous = start
for step, t in times.items():
    print(f"{step + ':':10s} {(t - previous) * 1000:7.1f} ms")
    previous = t
print(f"{'total:':10s} {(previous - start) * 1000:7.1f} ms")

difference = image - filtered  # what the filter removed
# Each panel at exactly one screen pixel per image pixel: scaling by a fraction
# makes moire lines in the noise of the difference.
size, gap, title_height, dpi = image.shape[0], 16, 32, 100
width, height = 3 * size + 4 * gap, size + 2 * gap + title_height
fig = plt.figure(figsize=(width / dpi, height / dpi), dpi=dpi)
for i, (title, picture, scale) in enumerate([
        ("input", image, (image.min(), image.max())),
        ("direct volume filter, volume >= 200", filtered, (image.min(), image.max())),
        ("difference (input - output)", difference, (0, difference.max()))]):
    ax = fig.add_axes((((i + 1) * gap + i * size) / width, gap / height, size / width, size / height))
    ax.imshow(picture, cmap="gray", vmin=scale[0], vmax=scale[1], interpolation="nearest")
    ax.set_title(title)
    ax.axis("off")
if plt.get_backend().lower() in ("agg", "pdf", "ps", "svg", "pgf", "cairo", "template"):  # no window to show it in
    plt.savefig("volume_filter.png", dpi=dpi)
    print("no interactive matplotlib backend: wrote volume_filter.png")
else:
    plt.show()
