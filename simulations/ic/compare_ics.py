#!/usr/bin/env python3
"""
compare_ics.py
Compares two SWIFT IC snapshots by plotting a 10% depth slice along Z.
Layout: 2 rows (DM, Baryons) x 3 columns (IC1, IC2, Overlap)

Usage:
    python compare_ics.py <path_ic1> <path_ic2> [--output out.png] [--label1 NAME1] [--label2 NAME2]
"""

import argparse
import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from pathlib import Path

# ── colors ────────────────────────────────────────────────────────────────────
C1_DM  = "#00cfff"   # IC1 DM
C2_DM  = "#ff6b35"   # IC2 DM
C1_BAR = "#a8ff78"   # IC1 baryons
C2_BAR = "#ff78c4"   # IC2 baryons

PT_SIZE = 0.05
ALPHA_SINGLE = 0.25
ALPHA_OVERLAP = 0.15

# ── helpers ───────────────────────────────────────────────────────────────────

def load_positions(path: str, part_type: str) -> np.ndarray:
    """Load positions for PartType0 (gas/baryons) or PartType1 (DM)."""
    with h5py.File(path, "r") as f:
        if part_type not in f:
            return np.empty((0, 3), dtype=np.float32)
        pos = f[part_type]["Coordinates"][:]
    return pos.astype(np.float32)


def get_box_size(path: str) -> float:
    with h5py.File(path, "r") as f:
        # Try Header first, then fall back to Units
        header = f["Header"]
        try:
            box = float(header.attrs["BoxSize"])
        except Exception:
            box = float(header.attrs["BoxSize"][0])
    return box


def slice_particles(pos: np.ndarray, box: float, frac: float = 0.10, axis: int = 2) -> np.ndarray:
    """Return particles within a slab of depth frac*box centred on the box midpoint."""
    mid = box * 0.5
    half = box * frac * 0.5
    mask = np.abs(pos[:, axis] - mid) < half
    return pos[mask]


def scatter(ax, pos, color, label, alpha=ALPHA_SINGLE):
    if len(pos) == 0:
        ax.text(0.5, 0.5, "no particles", transform=ax.transAxes,
                ha="center", va="center", color="white", fontsize=9)
        return
    ax.scatter(pos[:, 0], pos[:, 1],
               s=PT_SIZE, c=color, alpha=alpha, linewidths=0,
               rasterized=True, label=label)


# ── main ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="Compare two SWIFT IC snapshots.")
    parser.add_argument("ic1", help="Path to first IC HDF5 file")
    parser.add_argument("ic2", help="Path to second IC HDF5 file")
    parser.add_argument("--output", default="ic_comparison.png", help="Output PNG path")
    parser.add_argument("--label1", default=None, help="Label for IC1")
    parser.add_argument("--label2", default=None, help="Label for IC2")
    parser.add_argument("--slice-frac", type=float, default=0.10,
                        help="Fraction of box depth for Z-slice (default 0.10)")
    args = parser.parse_args()

    label1 = args.label1 or Path(args.ic1).stem
    label2 = args.label2 or Path(args.ic2).stem

    print(f"Loading IC1: {args.ic1}")
    box1 = get_box_size(args.ic1)
    dm1_all  = load_positions(args.ic1, "PartType1")
    bar1_all = load_positions(args.ic1, "PartType0")

    print(f"Loading IC2: {args.ic2}")
    box2 = get_box_size(args.ic2)
    dm2_all  = load_positions(args.ic2, "PartType1")
    bar2_all = load_positions(args.ic2, "PartType0")

    if abs(box1 - box2) / box1 > 0.01:
        print(f"WARNING: box sizes differ ({box1:.2f} vs {box2:.2f}), using IC1 box.")
    box = box1

    frac = args.slice_frac
    print(f"Slicing {frac*100:.0f}% of box (Z-axis, centred at {box/2:.1f})")

    dm1  = slice_particles(dm1_all,  box, frac)
    dm2  = slice_particles(dm2_all,  box, frac)
    bar1 = slice_particles(bar1_all, box, frac)
    bar2 = slice_particles(bar2_all, box, frac)

    print(f"  DM   particles in slice — IC1: {len(dm1):,}  IC2: {len(dm2):,}")
    print(f"  Gas  particles in slice — IC1: {len(bar1):,}  IC2: {len(bar2):,}")

    # ── figure ────────────────────────────────────────────────────────────────
    fig, axes = plt.subplots(2, 3, figsize=(15, 10),
                             facecolor="#0a0a0a",
                             gridspec_kw={"hspace": 0.08, "wspace": 0.04})

    lim = (0, box)

    row_labels = ["DM (PartType1)", "Baryons (PartType0)"]
    col_labels = [label1, label2, f"{label1}  +  {label2}"]

    data = [
        # (pos_ic1,  color_ic1,  pos_ic2,  color_ic2)
        (dm1,  C1_DM,  dm2,  C2_DM),
        (bar1, C1_BAR, bar2, C2_BAR),
    ]

    for row, (p1, c1, p2, c2) in enumerate(data):
        for col in range(3):
            ax = axes[row, col]
            ax.set_facecolor("#0a0a0a")
            ax.set_xlim(*lim)
            ax.set_ylim(*lim)
            ax.set_aspect("equal")
            ax.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
            for spine in ax.spines.values():
                spine.set_edgecolor("#333333")

            if col == 0:
                scatter(ax, p1, c1, label1)
            elif col == 1:
                scatter(ax, p2, c2, label2)
            else:
                scatter(ax, p1, c1, label1, alpha=ALPHA_OVERLAP)
                scatter(ax, p2, c2, label2, alpha=ALPHA_OVERLAP)
                if len(p1) > 0 and len(p2) > 0:
                    ax.legend(loc="upper right", fontsize=7,
                              markerscale=20, framealpha=0.3,
                              facecolor="#111111", edgecolor="#444444",
                              labelcolor="white")

            # column titles (top row only)
            if row == 0:
                ax.set_title(col_labels[col], color="white", fontsize=11,
                             pad=8, fontweight="bold")

            # row labels (left column only)
            if col == 0:
                ax.set_ylabel(row_labels[row], color="#aaaaaa", fontsize=10,
                              labelpad=6)
                ax.yaxis.set_label_position("left")
                ax.tick_params(labelleft=False)

    # slice info annotation
    fig.text(0.5, 0.01,
             f"Z-slice: central {frac*100:.0f}% of box  |  box = {box:.1f} Mpc/h  |  X–Y projection",
             ha="center", color="#666666", fontsize=9)

    out = args.output
    plt.savefig(out, dpi=180, bbox_inches="tight", facecolor=fig.get_facecolor())
    print(f"Saved → {out}")


if __name__ == "__main__":
    main()
