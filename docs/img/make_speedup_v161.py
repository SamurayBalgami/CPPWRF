#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Draw docs/img/speedup_v161.svg: CPPWRF 1.6.1 steady-stepping speed-ups on one GPU against GNU WRF v4.8.0.

Data: the 1.6.1 GPU timings (commit 418e0e60, Colab G4, NVIDIA RTX PRO 6000 Blackwell, nvcc 13.1.115, 4 host
threads, history off, median ms/step of 5 timed runs) divided into the WRF medians of the 1.2.1 benchmark session
(WRF v4.8.0, gfortran 14.2, MPICH, best of the screened MPI / MPI + OpenMP layouts on the same machine type: 24-core
AMD EPYC 9B45, 48 vCPUs; WRF was not re-run in the 1.6.1 session). Protocol: tools/bench/PROTOCOL.md.

Run: python3 docs/img/make_speedup_v161.py (writes the SVG next to this script).
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CASES = ["C1\n119×89×44, 15 km\nradt 15 min, 24 h",
         "C2\n359×269×44, 15 km\nradt 15 min, 6 h",
         "C3\nC1 grid, Morrison\nradt 1 min, 6 h",
         "C4\nC1 + two-way 5 km nest\nradt 1 min, 6 h"]
# steady ms/step, history off
WRF_R4 = [46.5, 478.4, 196.9, 501.1]        # stock real*4 (-O2), best layout
WRF_R4T = [40.9, 427.4, 151.4, 402.3]       # real*4 -O3 -march=native, best layout
WRF_R8 = [72.8, 842.3, 241.6, 704.5]        # stock real*8, best layout
GPU_FP32ID = [7.7, 42.8, 25.9, 51.9]        # CUDA FP32 identity (default GPU build)
GPU_FP64 = [25.2, 150.4, 80.2, 154.4]       # CUDA FP64

SERIES = [
    ("CUDA FP32 identity vs WRF real*4 (stock -O2)", [w / g for w, g in zip(WRF_R4, GPU_FP32ID)], "#1f6f8b"),
    ("CUDA FP32 identity vs WRF real*4 (-O3 -march=native)", [w / g for w, g in zip(WRF_R4T, GPU_FP32ID)], "#6aaed6"),
    ("CUDA FP64 vs WRF real*8 (stock -O2)", [w / g for w, g in zip(WRF_R8, GPU_FP64)], "#d98c2b"),
]


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "svg.hashsalt": "cppwrf",
                         "svg.fonttype": "none"})
    fig, ax = plt.subplots(figsize=(8.0, 4.2), dpi=100)
    fig.patch.set_facecolor("white")
    width = 0.26
    for k, (label, vals, color) in enumerate(SERIES):
        xs = [i + (k - 1) * width for i in range(len(CASES))]
        bars = ax.bar(xs, vals, width * 0.92, label=label, color=color)
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.15, f"{v:.1f}×", ha="center", va="bottom", fontsize=8.5)
    ax.set_xticks(range(len(CASES)))
    ax.set_xticklabels(CASES, fontsize=8.5)
    ax.set_ylabel("steady-stepping speed-up (WRF time / CPPWRF time)")
    ax.set_ylim(0, 15.5)
    ax.axhline(1.0, color="#888888", lw=0.8, ls="--")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color="#e5e5e5", lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", fontsize=8.5, frameon=False)
    ax.set_title("CPPWRF 1.6.1 on one NVIDIA RTX PRO 6000 Blackwell vs GNU WRF v4.8.0 on 24 EPYC 9B45 cores",
                 fontsize=10)
    fig.tight_layout()
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "speedup_v161.svg")
    fig.savefig(out, format="svg", metadata={"Date": None, "Creator": None})
    print(out)


if __name__ == "__main__":
    main()
