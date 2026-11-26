#!/usr/bin/env python3
"""
Stage 17 - the effective cut-off k_max of the Poisson term, measured from the
gas, which is what tests/t11 needs and what b(k,z) scales as k_max^-2 with.

THE ARGUMENT

The Poisson term is white noise in the matter, P3D = A_P. The forest sees
the gas, which follows the matter on large scales and is smoothed by
pressure on small ones. Write the gas response as a filter,

    W^2(k) = [P_gas(k) / P_matter(k)] / [the same at low k],

measured in the same run at the same redshift. Then the white-noise term
reaches the gas as A_P W^2(k), and for k_par << k_max

    Delta P1D = (1/2pi) int k A_P W^2 dk = (A_P / 4pi) * 2 int k W^2 dk.

t11 uses a sharp cut, (A_P / 4pi) k_max^2. The two are equal for

    k_max,eff^2 = 2 int_0^k_lim k W^2(k) dk

with no assumption about the shape of W. As a check, W^2 = exp(-k^2/k_F^2)
is fitted where 0.1 < W^2 < 0.9; for that shape k_max,eff = k_F exactly.

LIMITS, reported for every number

  - k_lim is where the gas spectrum's signal-to-noise (SWIFT's P/P_noise)
    falls below --snr-min, which is about the gas particle Nyquist. If W^2
    has not fallen by k_lim, k_max,eff is a LOWER bound and the script says
    so, with W^2(k_lim).
  - W^2 is gas over matter, so it contains everything that separates the
    gas from the matter at that scale, the QLA drain included. That is the
    right object for the forest, and it is not purely pressure.
  - SWIFT normalises every species to the matter mean (stage 14); the
    normalisation at low k removes that constant.

Units: k in Mpc^-1 comoving (SWIFT's), and h/Mpc for t11 --units hmpc.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from common import runs  # noqa: E402

H = 0.681
trapz = getattr(np, "trapezoid", None) or np.trapz


def load(run_dir, kind):
    out = {}
    for f in sorted(glob.glob(os.path.join(run_dir, "power_spectra", f"power_{kind}_[0-9]*.txt"))):
        a = np.loadtxt(f, ndmin=2)
        if a.size:
            out[round(float(a[0, 0]), 3)] = (a[:, 1], a[:, 2], a[:, 3] if a.shape[1] > 3 else np.zeros(len(a)))
    return out


def measure(kg, Pg, Ng, km, Pm, snr_min, k_norm):
    Pm_i = np.exp(np.interp(np.log(kg), np.log(km), np.log(np.maximum(Pm, 1e-300))))
    r = Pg / Pm_i
    norm = float(np.median(r[kg < k_norm]))
    W2 = r / norm
    snr = Pg / np.maximum(Ng, 1e-300)
    bad = np.where(snr < snr_min)[0]
    i_lim = bad[0] if bad.size else len(kg)
    k, w = kg[:i_lim], W2[:i_lim]
    kmax_eff = float(np.sqrt(2 * trapz(k * w, k)))
    # Gaussian check
    s = (w > 0.1) & (w < 0.9)
    kF = np.nan
    if s.sum() >= 4:
        # ln W2 = -k^2/kF^2  ->  slope of ln W2 vs k^2
        sl = np.polyfit(k[s] ** 2, np.log(w[s]), 1)[0]
        kF = float(np.sqrt(-1 / sl)) if sl < 0 else np.nan
    k_half = float(np.interp(0.5, w[::-1], k[::-1])) if (w < 0.5).any() else np.nan
    return dict(k_lim=float(k[-1]), W2_at_klim=float(w[-1]), kmax_eff=kmax_eff,
                kF_gauss=kF, k_half=k_half, W2_max=float(w.max()),
                k_W2max=float(k[np.argmax(w)]), lower_bound=bool(w[-1] > 0.1),
                k=k, W2=w)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", default=["cdm40", "fct40", "lr_zreio75_cdm", "lr_zreio75_fct"])
    ap.add_argument("--z", type=float, nargs="+", default=[5.0, 4.0, 3.0, 2.2, 2.0])
    ap.add_argument("--snr-min", type=float, default=3.0)
    ap.add_argument("--k-norm", type=float, default=0.5, help="Mpc^-1, normalise W^2 below this")
    ap.add_argument("--out", default="figures/filtering_scale")
    a = ap.parse_args()

    rows, curves = [], {}
    print(f"{'run':>16s} {'z':>4s}  {'k_lim':>6s} {'W2(k_lim)':>9s}  {'kmax_eff':>8s} "
          f"{'[h/Mpc]':>8s}  {'k_F gauss':>9s} {'k_1/2':>6s}  {'max W2 @ k':>12s}   (Mpc^-1)")
    for name in a.runs:
        d = runs.run_dir(name)
        G, M = load(d, "gas"), load(d, "matter")
        for z in a.z:
            if z not in G or z not in M:
                continue
            kg, Pg, Ng = G[z]
            km, Pm, _ = M[z]
            m = measure(kg, Pg, Ng, km, Pm, a.snr_min, a.k_norm)
            curves[f"{name}__z{z:g}__k"] = m.pop("k")
            curves[f"{name}__z{z:g}__W2"] = m.pop("W2")
            m.update(run=name, z=z)
            rows.append(m)
            flag = "  LOWER BOUND" if m["lower_bound"] else ""
            print(f"{name:>16s} {z:4g}  {m['k_lim']:6.2f} {m['W2_at_klim']:9.3f}  "
                  f"{m['kmax_eff']:8.3f} {m['kmax_eff'] / H:8.3f}  {m['kF_gauss']:9.3f} "
                  f"{m['k_half']:6.2f}  {m['W2_max']:5.2f} @ {m['k_W2max']:5.2f}{flag}")

    np.savez(a.out + ".npz", **curves)
    with open(a.out + ".json", "w") as fh:
        json.dump(dict(rows=rows, snr_min=a.snr_min, k_norm=a.k_norm,
                       units="k in Mpc^-1 comoving; kmax_eff/0.681 for h/Mpc"), fh, indent=1)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4.5))
        for key in curves:
            if key.endswith("__k") and "__z3__" in key:
                nm = key[:-3]
                ax.semilogx(curves[key], curves[nm + "__W2"], label=nm.replace("__", " "))
        ax.axhline(1, c="k", lw=0.5)
        ax.set_xlabel(r"$k$ [Mpc$^{-1}$]")
        ax.set_ylabel(r"$W^2 = (P_{gas}/P_m)/(\mathrm{low}\ k)$")
        ax.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(a.out + ".png", dpi=130)
    except Exception as e:
        print("figure skipped:", e)
    print(f"written {a.out}.json/.npz/.png")


if __name__ == "__main__":
    main()
