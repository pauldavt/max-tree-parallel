"""Shape filters on a synthetic 3D volume: tubes, sheets and blobs.

The volume holds bright tubes (gently curved, like vessels or fibres), thin
discs (sheets, like membranes) and ellipsoids (blobs, like cells) of many
sizes and brightnesses on noise, apart (each placed where, grown by 3
voxels, it meets no other). A user-defined leaffix attribute, a statistic of
each node's component, gives every node of the max-tree the size and second
moments of its component, and from them its three axes,
length >= width >= thickness: a tube is long and narrow, a sheet wide and
thin, a blob about as long as it is thick. Shape is not increasing (a tube can be part of a larger
blob-like region), so each class is kept by the subtractive filter: every
node not of that class lowers its subtree by its contrast to its parent. (The
direct filter, which gives every voxel the value of its nearest kept
ancestor, would turn the merged regions of touching objects that look like
a class into flat plateaus.)

Prints the time of each step and shows, in 3D with PyVista (the views turn
together with the mouse), the input as a volume rendering and the three
filtered volumes as lit isosurfaces (of the volumes blurred a little for the
drawing only), labelled with their criteria, and, with
matplotlib, their maximum-intensity projections along z (or, without a window
backend for matplotlib, writes them to shape_filter_3d.png and
shape_filter_3d_projections.png). Needs PyVista and matplotlib.

Build pypmt first (see README.md, Python), then run from anywhere:
    python python/shape_filter_3d_example.py
"""

import os
import sys
import time

sys.path.insert(0, os.environ.get("PYPMT_BUILD", os.path.join(os.path.dirname(__file__), "..", "build")))

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import PIL.Image
import pyvista as pv
import pmt_jit as jit
import pypmt

# Count, mean and centred second moments (M2 = sum of (p - mean)(p - mean)^T),
# merged with Chan et al.'s pairwise update: no large sums are subtracted, so
# floats keep their precision for any node size.
moments = jit.compile("""
struct Attribute {
    std::uint32_t n;
    float mx, my, mz;                 // the mean position
    float cxx, cyy, czz, cxy, cxz, cyz;  // M2

    static Attribute w(std::uint32_t col, std::uint32_t row, std::uint32_t slice) {
        return {1, float(col), float(row), float(slice), 0, 0, 0, 0, 0, 0};
    }

    static Attribute oplus(const Attribute& a, const Attribute& b) {
        const std::uint32_t n = a.n + b.n;
        const float fb = float(b.n) / float(n);  // b's share
        const float dx = b.mx - a.mx, dy = b.my - a.my, dz = b.mz - a.mz;
        const float s = float(a.n) * fb;  // a.n * b.n / n
        return {n,
                a.mx + dx * fb, a.my + dy * fb, a.mz + dz * fb,
                a.cxx + b.cxx + dx * dx * s, a.cyy + b.cyy + dy * dy * s, a.czz + b.czz + dz * dz * s,
                a.cxy + b.cxy + dx * dy * s, a.cxz + b.cxz + dx * dz * s, a.cyz + b.cyz + dy * dz * s};
    }
};
""")

# The volume: (z, y, x), every object a peak whose level sets have its shape.
size = 128
rng = np.random.default_rng(3)
volume = np.zeros((size, size, size), np.float32)


occupied = np.zeros(volume.shape, bool)  # the objects, grown by the margin
margin = 3  # voxels of background around every object: no two touch


def box(center, radii, rotation):
    """The box around an ellipsoid (rotation's columns: its axes) and q, the
    sum of (offset along an axis / radius)^2, on it: q < 1 inside."""
    lo = np.maximum(np.floor(center - radii.max()).astype(int), 0)
    hi = np.minimum(np.ceil(center + radii.max()).astype(int) + 1, size)
    z, y, x = np.ogrid[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
    q = 0
    for axis in range(3):
        u = (rotation[0, axis] * (z - center[0]) + rotation[1, axis] * (y - center[1])
             + rotation[2, axis] * (x - center[2]))
        q = q + (u / radii[axis]) ** 2
    return (slice(lo[0], hi[0]), slice(lo[1], hi[1]), slice(lo[2], hi[2])), q


def place(parts, brightness):
    """Paints an object made of ellipsoids (center, radii, rotation), each a
    peak brightness * (1 - q), if it lies inside the volume and its parts,
    grown by the margin, touch no other object; returns whether it did."""
    for center, radii, rotation in parts:
        reach = radii.max() + margin
        if np.any(center - reach < 0) or np.any(center + reach > size - 1):
            return False
        where, q = box(center, radii + margin, rotation)
        if np.any(occupied[where] & (q < 1)):
            return False
    for center, radii, rotation in parts:
        where, q = box(center, radii, rotation)
        np.maximum(volume[where], (brightness * np.clip(1 - q, 0, None)).astype(np.float32), out=volume[where])
        where, q = box(center, radii + margin, rotation)
        occupied[where] |= q < 1
    return True


def random_rotation():
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    return q * np.sign(np.diag(r))


def tube():
    """A quadratic Bezier curve 50-100 long, bowed by at most 10, of radius 2-3:
    spheres every quarter voxel along it."""
    start = rng.uniform(0, size, 3)
    direction = rng.normal(size=3)
    end = start + rng.uniform(50, 100) * direction / np.linalg.norm(direction)
    control = (start + end) / 2 + rng.uniform(-10, 10, 3)
    radius = np.full(3, rng.uniform(2, 3))
    return [((1 - t) ** 2 * start + 2 * t * (1 - t) * control + t**2 * end, radius, np.eye(3))
            for t in np.linspace(0, 1, int(4 * np.linalg.norm(end - start)))]


def sheet():
    """A disc of radius 12-24, 4 voxels thick."""
    radius = rng.uniform(12, 24)
    return [(rng.uniform(0, size, 3), np.array([2.0, radius, radius]), random_rotation())]


def blob():
    """An ellipsoid of radius 4-10, its axes within 1.4 of each other."""
    return [(rng.uniform(0, size, 3), rng.uniform(4, 10) * rng.uniform(1 / 1.2, 1.2, 3), random_rotation())]


# The largest first; random places until each fits (or 2000 tries).
for make, count in [(tube, 10), (sheet, 8), (blob, 14)]:
    placed = 0
    for _ in range(2000):
        if placed == count:
            break
        placed += place(make(), rng.uniform(0.5, 1))

noise = 0.6  # background noise: uniform in [0, noise)
image = volume + np.float32(noise) * rng.random(volume.shape, dtype=np.float32)

start = time.perf_counter()
moments.build(image.dtype)  # compiles the attribute, or loads it from the cache
print(f"{'JIT:':12s} {(time.perf_counter() - start) * 1000:7.1f} ms (one-time, then cached)")

times = {}
start = time.perf_counter()

# 1. The max-tree (6-connectivity) and its sorted edges.
parents = pypmt.maxtree(image, connectivity=6)
edges = pypmt.sort_edges(parents)
times["max-tree"] = time.perf_counter()

# 2. The moments of every node (a leaffix).
attr = moments.leaffix(edges, shape=image.shape)
times["moments"] = time.perf_counter()

# 3. The axes of every node of 50 to 12000 voxels (the objects' sizes; larger
#    nodes are objects with background): l1 >= l2 >= l3 (length, width,
#    thickness), the square roots of the covariance's eigenvalues (each plus
#    1/12, a voxel's own variance, so that one voxel thin is not 0).
big = np.flatnonzero((attr["n"] >= 50) & (attr["n"] <= 12000))
a = attr[big]
cov = np.empty((big.size, 3, 3))
for i, (p, q) in enumerate([("x", "x"), ("y", "y"), ("z", "z")]):
    cov[:, i, i] = a["c" + p + q]
cov[:, 0, 1] = cov[:, 1, 0] = a["cxy"]
cov[:, 0, 2] = cov[:, 2, 0] = a["cxz"]
cov[:, 1, 2] = cov[:, 2, 1] = a["cyz"]
cov /= a["n"][:, None, None]
length, width, thickness = np.sqrt(np.linalg.eigvalsh(cov) + 1 / 12).T[::-1]
long, flat = length / width, width / thickness  # high for tubes, for sheets
times["shape"] = time.perf_counter()

# 4. One subtractive filter per class: each node of another class (or of
#    another size) lowers its subtree by its contrast; the roots are kept.
roots = parents.reshape(-1) == np.arange(parents.size, dtype=parents.dtype)
classes = {  # each class's criterion, and its formula for the figure (l1, l2, l3: the axes)
    "tubes": ((long >= 2.5) & (long >= flat), "ℓ₁/ℓ₂ ≥ 2.5, ℓ₁/ℓ₂ ≥ ℓ₂/ℓ₃"),
    "sheets": ((flat >= 2.5) & (flat > long), "ℓ₂/ℓ₃ ≥ 2.5, ℓ₂/ℓ₃ > ℓ₁/ℓ₂"),
    "blobs": ((long < 1.8) & (flat < 1.8), "ℓ₁/ℓ₂ < 1.8, ℓ₂/ℓ₃ < 1.8"),
}
filtered = {}
for name, (criterion, _) in classes.items():
    kept = roots.copy()
    kept[big[criterion]] = True
    filtered[name] = pypmt.subtractive_filter(image, edges, kept)
times["filters"] = time.perf_counter()

previous = start
for step, t in times.items():
    print(f"{step + ':':12s} {(t - previous) * 1000:7.1f} ms")
    previous = t
print(f"{'total:':12s} {(previous - start) * 1000:7.1f} ms")

results = [("input", image)] + list(filtered.items())
no_window = plt.get_backend().lower() in ("agg", "pdf", "ps", "svg", "pgf", "cairo", "template")

# 3D (PyVista): the input as a volume rendering (the noise transparent), each
# class as its isosurface, smooth-shaded under three lights; the views share
# one camera (they turn together with the mouse). The labels are in DejaVu Sans
# (matplotlib's font), which has the formulas' characters.
font = os.path.join(matplotlib.get_data_path(), "fonts", "ttf", "DejaVuSans.ttf")
grid = pv.ImageData(dimensions=(size, size, size))  # x fastest: the (z, y, x) array in C order
colours = {"tubes": "tomato", "sheets": "mediumseagreen", "blobs": "royalblue"}
titles = ["input", "tubes", "sheets", "blobs"]
labels = {name: f"{name}\n{text}" for name, (_, text) in classes.items()}
labels["input"] = "input\nℓ₁ ≥ ℓ₂ ≥ ℓ₃, ℓᵢ² = λᵢ + 1/12\nλᵢ: covariance eigenvalues"
volume_grid = grid.copy()
volume_grid.point_data["value"] = image.reshape(-1)
surfaces = {}
for name in classes:
    # The objects (the background is 0 after the filter), for the drawing only
    # blurred (Gaussian, 1 voxel: the noise voxels attached to an object's
    # nodes fall below the level) and the surface smoothed a little (Taubin:
    # does not shrink) against the voxel staircase.
    grid.point_data["value"] = filtered[name].reshape(-1)
    surface = grid.gaussian_smooth(std_dev=1.0, scalars="value").contour([0.1], scalars="value")
    surfaces[name] = surface.smooth_taubin(n_iter=30, pass_band=0.05) if surface.n_points else None


def plot_3d(rows, cols, panel, font_size):
    """The four views in rows x cols panels of panel = (width, height) pixels."""
    plotter = pv.Plotter(shape=(rows, cols), window_size=(cols * panel[0], rows * panel[1]), border=False,
                         off_screen=no_window, lighting="three lights")
    plotter.set_background("#1e1e24")  # no anti-aliasing: it hides the volume rendering (Mesa's OpenGL)
    for i, title in enumerate(titles):
        plotter.subplot(i // cols, i % cols)
        plotter.add_text(labels[title], position="upper_edge", font_size=font_size, color="white", font_file=font)
        plotter.add_mesh(grid.outline(), color="#55555f", line_width=2)  # faint
        if title == "input":
            # Opacity at 11 values from 0 to the top (a list: PyVista
            # interpolates it): the noise a faint haze, the objects above it.
            top = 1 + noise
            opacity = np.interp(np.linspace(0, top, 11), [0, noise, noise + 0.15, top], [0, 0.02, 0.3, 0.9]).tolist()
            plotter.add_volume(volume_grid, scalars="value", cmap="bone", clim=(0, top), opacity=opacity,
                               show_scalar_bar=False)
            continue
        if surfaces[title] is not None:
            plotter.add_mesh(surfaces[title], color=colours[title], smooth_shading=True, specular=0.5,
                             specular_power=30, ambient=0.1)
        plotter.enable_ssao(radius=4)  # ambient occlusion: darker where surfaces meet
    plotter.link_views()
    plotter.camera_position = "iso"
    plotter.camera.Azimuth(20)  # turned a little around the vertical axis
    plotter.reset_camera()
    plotter.camera.zoom(0.95)
    up = np.array(plotter.camera.up) * 14  # the boxes a little lower, under the labels
    plotter.camera.position = tuple(np.array(plotter.camera.position) + up)
    plotter.camera.focal_point = tuple(np.array(plotter.camera.focal_point) + up)
    return plotter


# Maximum-intensity projections along z (matplotlib), at 2 screen pixels per
# voxel (a whole number: fractions make moire lines in the noise).
mip = {name: v.max(axis=0) for name, v in results}
lo, hi = mip["input"].min(), mip["input"].max()
projections = [mip[name] for name, _ in results]
scale, gap, title_height, dpi = 2, 16, 32, 100
side = scale * size
width, height = len(titles) * side + (len(titles) + 1) * gap, side + 2 * gap + title_height
fig = plt.figure(figsize=(width / dpi, height / dpi), dpi=dpi)
for i, title in enumerate(titles):
    ax = fig.add_axes((((i + 1) * gap + i * side) / width, gap / height, side / width, side / height))
    picture = np.repeat(np.repeat(projections[i], scale, axis=0), scale, axis=1)
    ax.imshow(picture, cmap="gray", vmin=lo, vmax=hi, interpolation="nearest")
    ax.set_title(f"{title}, projection")
    ax.axis("off")

if no_window:  # no window to show them in: a picture in one row, 700 pixels wide
    # Drawn at twice the size and shrunk (smooth edges: the renderer's own
    # anti-aliasing hides the volume rendering).
    picture = plot_3d(1, len(titles), (350, 430), 11).screenshot(return_img=True)
    PIL.Image.fromarray(picture).resize((700, 215), PIL.Image.LANCZOS).save("shape_filter_3d.png")
    plt.savefig("shape_filter_3d_projections.png", dpi=dpi)
    print("no interactive matplotlib backend: wrote shape_filter_3d.png and shape_filter_3d_projections.png")
else:
    plt.show(block=False)
    plot_3d(1, len(titles), (420, 520), 9).show()  # one row
