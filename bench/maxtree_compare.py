"""Max-tree construction time: pmt (all threads) against Higra and scikit-image.

Times only the construction of the max-tree of power-law noise images (beta
2: power spectrum 1/f^2, as the C++ tests' power_law_noise; 2D,
4-connectivity) from 4K up to 64M pixels, float32 and uint8 (the noise
scaled to 0-255) by default, or one of them with --dtype:

    pmt           pypmt.maxtree(image, connectivity=4)
    Higra         higra.component_tree_max_tree(graph, image) (the 4-adjacency
                  graph is built outside the timing)
    scikit-image  skimage.morphology.max_tree(image, connectivity=1)

A library is skipped at larger sizes once one run takes longer than
--max-seconds (default 20), so a slow one does not take hours. Each time is
the fastest of --reps runs (one run from 16M pixels on). Missing libraries
are left out. Writes a table of times to stdout, the times as CSV and a plot
of the throughput (maxtree_compare_<dtype>.csv, maxtree_compare.png: one
panel per type, float32 on top) with the processor and its cores in the
subtitle.

Usage, from the repository root after a Release build with pypmt (build/):

    pip install numpy matplotlib higra scikit-image
    python bench/maxtree_compare.py [--build build] [--dtype both|float32|uint8]
                                    [--max-log2 26] [--max-seconds 20]
                                    [--reps 3] [--out .]
"""

import argparse
import csv
import os
import platform
import subprocess
import sys
import time

import numpy as np


def cpu_name():
    system = platform.system()
    try:
        if system == "Linux":
            with open("/proc/cpuinfo") as f:
                for line in f:
                    if line.startswith(("model name", "Model", "Hardware")):
                        return line.split(":", 1)[1].strip()
        elif system == "Darwin":
            return subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
        elif system == "Windows":
            out = subprocess.check_output(
                ["powershell", "-NoProfile", "-Command", "(Get-CimInstance Win32_Processor).Name"], text=True)
            return out.strip().splitlines()[0].strip()
    except (OSError, subprocess.SubprocessError, IndexError):
        pass
    return platform.processor() or "unknown processor"


def physical_cores():
    try:
        import psutil
        n = psutil.cpu_count(logical=False)
        if n:
            return n
    except ImportError:
        pass
    system = platform.system()
    try:
        if system == "Linux":
            cores, phys, core = set(), None, None
            with open("/proc/cpuinfo") as f:
                for line in f:
                    if line.startswith("physical id"):
                        phys = line.split(":")[1].strip()
                    elif line.startswith("core id"):
                        core = line.split(":")[1].strip()
                    elif not line.strip() and core is not None:
                        cores.add((phys, core))
                        phys = core = None
            if core is not None:
                cores.add((phys, core))
            if cores:
                return len(cores)
        elif system == "Darwin":
            return int(subprocess.check_output(["sysctl", "-n", "hw.physicalcpu"], text=True))
        elif system == "Windows":
            out = subprocess.check_output(
                ["powershell", "-NoProfile", "-Command",
                 "(Get-CimInstance Win32_Processor | Measure-Object NumberOfCores -Sum).Sum"], text=True)
            return int(out.strip())
    except (OSError, subprocess.SubprocessError, ValueError):
        pass
    return None


def power_law_noise(shape, beta, rng):
    """float32 noise with power spectrum 1/|f|^beta: white noise scaled by
    |f|^(-beta/2) in the Fourier domain, without the zero frequency."""
    white = rng.standard_normal(shape, dtype=np.float32)
    spectrum = np.fft.rfft2(white)
    fy = np.fft.fftfreq(shape[0]).astype(np.float32)[:, None]
    fx = np.fft.rfftfreq(shape[1]).astype(np.float32)[None, :]
    f2 = fy * fy + fx * fx
    f2[0, 0] = np.inf  # removes the zero frequency
    spectrum *= f2 ** (-beta / 4)
    return np.fft.irfft2(spectrum, s=shape).astype(np.float32)


def to_uint8(img):
    """The noise scaled to 0-255."""
    lo, hi = float(img.min()), float(img.max())
    return np.rint((img - lo) * (255.0 / (hi - lo))).astype(np.uint8)


def load_libraries(build):
    libs = {}
    sys.path.insert(0, os.path.abspath(build))
    try:
        import pypmt
        libs["pmt"] = (lambda img: pypmt.maxtree(img, connectivity=4), None)
        libs["pmt_threads"] = pypmt.available_threads()
    except ImportError as e:
        sys.exit(f"pypmt not found in {build} ({e}): build it with -DPMT_BUILD_PYTHON=ON")
    try:
        import higra as hg

        def higra_tree(img, graph):
            return hg.component_tree_max_tree(graph, img)
        libs["Higra"] = (higra_tree, lambda img: hg.get_4_adjacency_graph(img.shape))
    except ImportError:
        print("Higra not installed: left out (pip install higra)")
    try:
        from skimage.morphology import max_tree
        libs["scikit-image"] = (lambda img: max_tree(img, connectivity=1), None)
    except ImportError:
        print("scikit-image not installed: left out (pip install scikit-image)")
    return libs


def measure(libs, names, dtype, args):
    """The fastest time of each library at each size, and the libraries stopped."""
    rng = np.random.default_rng(0)
    times = {n: {} for n in names}
    stopped = set()
    print(f"\n{dtype}\n{'pixels':>10} " + " ".join(f"{n:>14}" for n in names))
    for k in range(args.min_log2, args.max_log2 + 1):
        img = power_law_noise((2 ** (k // 2), 2 ** (k - k // 2)), args.beta, rng)
        if dtype == "uint8":
            img = to_uint8(img)
        reps = args.reps if k < 24 else 1
        row = []
        for n in names:
            if n in stopped:
                row.append(f"{'skipped':>14}")
                continue
            run, prepare = libs[n]
            extra = prepare(img) if prepare else None
            call = (lambda: run(img, extra)) if prepare else (lambda: run(img))
            if n == "pmt":
                call()  # warm-up: starts the thread pool
            best = float("inf")
            for _ in range(reps):
                t = time.perf_counter()
                result = call()
                best = min(best, time.perf_counter() - t)
                del result
                if best > args.max_seconds:
                    break
            times[n][k] = best
            if best > args.max_seconds:
                stopped.add(n)
            row.append(f"{best:12.6f} s")
        print(f"{2 ** k:>10} " + " ".join(row), flush=True)

    with open(os.path.join(args.out, f"maxtree_compare_{dtype}.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pixels"] + [f"{n} seconds" for n in names])
        for k in range(args.min_log2, args.max_log2 + 1):
            w.writerow([2 ** k] + [times[n].get(k, "") for n in names])
    return times, stopped


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", default="build", help="directory holding the pypmt module (default: build)")
    ap.add_argument("--dtype", choices=("both", "float32", "uint8"), default="both",
                    help="pixel types (default both, float32 first)")
    ap.add_argument("--layout", choices=("row", "column"), default="row",
                    help="panels side by side (row, default) or stacked (column), float32 first")
    ap.add_argument("--min-log2", type=int, default=12, help="smallest image: 2^n pixels (default 12)")
    ap.add_argument("--max-log2", type=int, default=26, help="largest image: 2^n pixels (default 26 = 64M)")
    ap.add_argument("--max-seconds", type=float, default=20.0,
                    help="skip a library at larger sizes once a run takes longer (default 20)")
    ap.add_argument("--reps", type=int, default=3, help="runs per size, fastest kept (default 3)")
    ap.add_argument("--beta", type=float, default=2.0, help="power-law exponent of the noise (default 2)")
    ap.add_argument("--out", default=".", help="directory for the CSV files and maxtree_compare.png (default .)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    dtypes = ("float32", "uint8") if args.dtype == "both" else (args.dtype,)
    cpu, cores = cpu_name(), physical_cores()
    cores_text = f"{cores} cores, " if cores else ""
    panels = []
    for dtype in dtypes:
        libs = load_libraries(args.build)
        threads = libs.pop("pmt_threads")
        names = [n for n in ("pmt", "Higra", "scikit-image") if n in libs]
        if not panels:
            machine = f"{cpu}, {cores_text}{os.cpu_count()} logical CPUs, this library on {threads} threads"
            print(machine)
            for module, name in (("higra", "Higra"), ("skimage", "scikit-image")):
                if name in libs:
                    print(f"{name} {sys.modules[module].__version__} (one thread)")
        times, stopped = measure(libs, names, dtype, args)
        panels.append((dtype, times, names, stopped))
    plot(panels, machine, args, threads)


def plot(panels, machine, args, threads):
    """One panel per pixel type, side by side or stacked, with one legend above them."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
        from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullLocator
    except ImportError:
        print("matplotlib not installed: no plot (pip install matplotlib)")
        return
    # Dark, on the background of the README's shape filter picture, in its font (matplotlib's own) and,
    # shown at 700 pixels, its text size (9 pt here).
    plt.rcParams["font.family"] = "DejaVu Sans"
    surface, text, text2, grid, axis = "#1e1e24", "#efefef", "#9c9c9c", "#34343c", "#55555f"
    colors = {"pmt": "#338ced", "Higra": "#e76624", "scikit-image": "#00a888"}
    labels = {"pmt": f"this library, {threads} threads", "Higra": "Higra", "scikit-image": "scikit-image"}
    row = args.layout == "row"
    count = len(panels)
    height = 1.45 + (3.2 if row else 2.75 * count)
    fig, axes = plt.subplots(1 if row else count, count if row else 1, figsize=(7.0, height), dpi=200,
                             sharex=True, sharey=True, squeeze=False)
    axes = axes.reshape(-1)
    fig.patch.set_facecolor(surface)
    step = 4 if row and count > 1 else 2
    ticks = [2 ** k for k in range(args.min_log2, args.max_log2 + 1, step)]
    def notes_of(dtype, stopped):
        return [f"{', '.join(sorted(stopped))} stopped after a run over {args.max_seconds:g} s"] if stopped else []
    lines = max(len(notes_of(p[0], p[3])) for p in panels)  # note lines under a panel's title
    shown = []
    for i, (ax, (dtype, times, names, stopped)) in enumerate(zip(axes, panels)):
        ax.set_facecolor(surface)
        for n in names:
            ks = sorted(times[n])
            xs = [2 ** k for k in ks]
            ys = [2 ** k / times[n][k] / 1e6 for k in ks]  # million pixels per second
            ax.plot(xs, ys, color=colors[n], lw=2, marker="o", ms=4.5, mec=surface, mew=1, zorder=3)
            if n not in shown:
                shown.append(n)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlim(2 ** (args.min_log2 - 0.4), 2 ** (args.max_log2 + 0.4))
        if not row or i == 0:
            ax.set_ylabel("million pixels per second", color=text2, fontsize=9)
        ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 3.0)))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.grid(True, which="major", color=grid, lw=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(axis)
        ax.tick_params(colors=text2, labelsize=9)
        notes = notes_of(dtype, stopped)
        ax.set_title(dtype, loc="left", color=text, fontsize=10, weight="bold", pad=6 + (2 + 12 * lines if row else 0))
        if notes:
            if row:  # one line each under the type, the panels being narrow
                ax.text(0, 1.015, "\n".join(notes), transform=ax.transAxes, color=text2, fontsize=9,
                        va="bottom", linespacing=1.15)
            else:
                ax.set_title(f"({', '.join(notes)})", loc="right", color=text2, fontsize=9, pad=6)
        if row or i == count - 1:
            ax.set_xticks(ticks)
            ax.set_xticklabels([f"{t // 1024}K" if t < 2 ** 20 else f"{t // 2 ** 20}M" for t in ticks])
            ax.set_xlabel("pixels", color=text2, fontsize=9)

    inch = 1.0 / height  # figure fraction of one inch
    fig.text(0.5, 1 - 0.12 * inch, "Max-tree construction throughput", fontsize=12, color=text,
             weight="bold", va="top", ha="center")
    fig.text(0.5, 1 - 0.42 * inch,
             f"{machine}\nPower-law noise (β = {args.beta:g}), 4-connectivity, fastest of {args.reps} runs "
             f"(1 from 16M pixels).", fontsize=9, color=text2, va="top", ha="center", multialignment="center")
    handles = [Line2D([], [], color=colors[n], lw=2, marker="o", ms=4.5, mec=surface, mew=1) for n in shown]
    fig.legend(handles, [labels[n] for n in shown], loc="upper center", bbox_to_anchor=(0.5, 1 - 0.85 * inch),
               ncol=len(shown), frameon=False, fontsize=9, labelcolor=text, handlelength=1.8,
               columnspacing=1.6)
    fig.subplots_adjust(left=0.1, right=0.97, top=1 - ((1.45 + 0.14 * lines) if row else 1.45) * inch, bottom=0.55 * inch,
                        hspace=0.24, wspace=0.08)
    path = os.path.join(args.out, "maxtree_compare.png")
    fig.savefig(path, facecolor=surface)
    print(f"wrote {path} and maxtree_compare_<dtype>.csv in {args.out}")


if __name__ == "__main__":
    main()
