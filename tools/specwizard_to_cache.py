#!/usr/bin/env python3
"""
SpecWizard tau -> a stage 01 cache, so that every downstream stage runs on
SpecWizard's optical depths exactly as it runs on ours.

This is the last link of the track in docs/PROTOCOL_2026-11-18_validation_suite.md:
Maria runs SpecWizard on a sightline subset listed in figures/los_manifest.tsv,
returns one HDF5, and this script turns it into the same .npz that
stages/01_extract_los.py writes. Stage 10 (and 04, t10, t11) then cannot tell
which extractor produced it, except through the `engine` key.

INPUT FORMAT (as returned on 2026-09-16, data/specwizard_tau_murgia_cdm_z5_20.hdf5):

    tau            [n_los, n_pix]   optical depth
    los_names      [n_los]          names of the lines, as in the SWIFT LOS file
    v_box_kms, dv_kms, n_pix        her velocity grid
    internal_grid_metadata          JSON with "redshift"
    tau_source, ion, yaml_file, ... provenance, copied into the cache

THE GRID, which is where this can go wrong

Our grid is the subset's own: v_box = BoxSize * a * H(z), with H from
`Cosmology/H [internal units]` in the LOS header (it includes Omega_r and the
massive neutrino), split into --npix pixels (2048). If SpecWizard used the
same H and the same number of pixels the grids are identical and tau is
copied as it is. That is what to ask for.

If they differ (in 2026-09 her H came from Omega_m and Omega_Lambda only:
2042 pixels, 0.30% short), the script REFUSES unless --resample linear is
given. Linear resampling in fraction of box cancels the H stretch exactly,
but it is a low-pass filter: power falls roughly as cos^4(k dv / 2), about
16% at k = 0.44 s/km (LOGBOOK 2026-09-16). Fine for tau_eff and for P1D
inside the DESI window; not for the highest-k bins. The cache records that
it was resampled.

CHECKS, all fatal unless stated

  - every line of the subset is in her file, and nothing else; the cache
    keeps the subset's order, so a pairing with our cache is line by line;
  - her redshift equals the subset header's to 1e-3;
  - tau finite and non-negative;
  - with --compare OUR_CACHE: pixel-by-pixel agreement after matching
    tau_eff, the median bias, and both raw tau_eff (reported, not fatal).

Usage
-----
    python tools/specwizard_to_cache.py \
        --sw external/specwizard/cdm40_z3.0_n1500_s1.hdf5 \
        --subset cache/los_subsets/cdm40_z3.0_n1500_s1.hdf5 \
        --out external/specwizard/cache_cdm40_z3.0_n1500_s1.npz \
        --compare cache/cache_cdm40_z3.0_n1500_s1.npz
"""
import argparse
import json
import os
import sys

import h5py
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from common import cache  # noqa: E402


def _s(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def read_subset(path, npix):
    """Our grid, from the SWIFT LOS subset header."""
    with h5py.File(path, "r") as f:
        hdr = f["Header"].attrs
        z = float(np.atleast_1d(hdr["Redshift"])[0])
        box = float(np.atleast_1d(hdr["BoxSize"])[0])           # comoving Mpc
        hz = float(np.atleast_1d(f["Cosmology"].attrs["H [internal units]"])[0])
        names = sorted(k for k in f.keys() if k.startswith("LOS_"))
    v_box = box / (1 + z) * hz
    return dict(z=z, box_mpc=box, hz=hz, v_box=v_box, dv=v_box / npix, names=names)


def read_specwizard(path):
    with h5py.File(path, "r") as f:
        tau = np.asarray(f["tau"][...], dtype=np.float64)
        names = [_s(n) for n in f["los_names"][...]]
        meta = {}
        for k in f.keys():
            d = f[k]
            if isinstance(d, h5py.Dataset) and d.ndim == 0:
                v = d[()]
                meta[k] = _s(v) if isinstance(v, (bytes, str)) else v.item() if hasattr(v, "item") else v
    grid = json.loads(meta.get("internal_grid_metadata", "{}") or "{}")
    z = grid.get("redshift")
    return tau, names, meta, (float(z) if z is not None else None)


def resample_linear(tau, npix_out):
    """Periodic linear interpolation in fraction of box."""
    n_in = tau.shape[1]
    x_in = np.arange(n_in) / n_in
    x_out = np.arange(npix_out) / npix_out
    xp = np.concatenate([x_in, [1.0]])
    out = np.empty((tau.shape[0], npix_out))
    for i, t in enumerate(tau):
        out[i] = np.interp(x_out, xp, np.concatenate([t, t[:1]]))
    return out


def tau_eff(t):
    return float(-np.log(np.mean(np.exp(-t))))


def compare(sw, ours_path, names):
    c = cache.load(ours_path)
    on = [n.decode() if isinstance(n, bytes) else str(n) for n in c.get("los_names", [])]
    if on:
        idx = {n: i for i, n in enumerate(on)}
        missing = [n for n in names if n not in idx]
        if missing:
            print(f"  compare: {len(missing)} of our lines not in {ours_path}; skipped")
            return
        ours = c.tau[[idx[n] for n in names]]
    else:
        ours = c.tau[: len(names)]
        print("  compare: our cache has no los_names; assuming the same order")
    if ours.shape != sw.shape:
        print(f"  compare: shapes differ {ours.shape} vs {sw.shape}; skipped")
        return
    te_o, te_s = tau_eff(ours), tau_eff(sw)
    # match tau_eff with one constant, as in the 2026-09-16 comparison
    lo, hi = 0.1, 10.0
    for _ in range(80):
        A = np.sqrt(lo * hi)
        if tau_eff(A * sw) > te_o:
            hi = A
        else:
            lo = A
    A = np.sqrt(lo * hi)
    m = (ours < 1) & (A * sw < 1) & (ours > 0)
    r = np.log(A * sw[m] / ours[m])
    print(f"  compare: tau_eff raw ours {te_o:.5f}  SpecWizard {te_s:.5f}   "
          f"constant that matches them A = {A:.5f}")
    print(f"           pixels with tau < 1 in both: {m.sum()} of {m.size}")
    print(f"           ln(SW*A / ours): median {np.median(r):+.4f}, "
          f"scatter (68% half-width) {0.5 * (np.percentile(r, 84) - np.percentile(r, 16)):.4f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--sw", required=True, help="SpecWizard output HDF5")
    ap.add_argument("--subset", required=True, help="the LOS subset it was run on")
    ap.add_argument("--out", required=True)
    ap.add_argument("--npix", type=int, default=2048)
    ap.add_argument("--resample", choices=["none", "linear"], default="none")
    ap.add_argument("--grid-tol", type=float, default=1e-4,
                    help="relative tolerance on v_box to accept her grid as ours")
    ap.add_argument("--compare", default=None, help="our stage 01 cache of the same subset")
    a = ap.parse_args()

    g = read_subset(a.subset, a.npix)
    tau, names, meta, z_sw = read_specwizard(a.sw)
    print(f"subset  {a.subset}: z={g['z']:.4f}  {len(g['names'])} lines  "
          f"v_box={g['v_box']:.4f} km/s  H={g['hz']:.4f}")
    print(f"SW      {a.sw}: {tau.shape[0]} lines x {tau.shape[1]} px  "
          f"v_box={meta.get('v_box_kms', float('nan')):.4f} km/s  z={z_sw}")

    # lines: exactly the subset's, in the subset's order
    have = {n: i for i, n in enumerate(names)}
    missing = [n for n in g["names"] if n not in have]
    extra = [n for n in names if n not in set(g["names"])]
    if missing or extra:
        raise SystemExit(f"line mismatch: {len(missing)} missing (e.g. {missing[:3]}), "
                         f"{len(extra)} not in the subset (e.g. {extra[:3]})")
    tau = tau[[have[n] for n in g["names"]]]

    if z_sw is None or abs(z_sw - g["z"]) > 1e-3:
        raise SystemExit(f"redshift mismatch: SpecWizard {z_sw}, subset {g['z']:.4f}")
    if not np.isfinite(tau).all() or (tau < 0).any():
        raise SystemExit("tau has non-finite or negative values")

    v_sw = float(meta.get("v_box_kms", np.nan))
    same = tau.shape[1] == a.npix and abs(v_sw / g["v_box"] - 1) < a.grid_tol
    resampled = False
    if not same:
        msg = (f"grid differs: {tau.shape[1]} px over {v_sw:.4f} km/s, ours "
               f"{a.npix} px over {g['v_box']:.4f} km/s "
               f"({100 * (v_sw / g['v_box'] - 1):+.3f}% in v_box)")
        if a.resample == "none":
            raise SystemExit(msg + ". Ask for SpecWizard with H from Cosmology/H and "
                             f"{a.npix} pixels, or pass --resample linear (low-pass, see docstring).")
        print("  " + msg + "; resampling linearly in fraction of box")
        tau = resample_linear(tau, a.npix)
        resampled = True

    te = tau_eff(tau)
    print(f"tau_eff raw (SpecWizard) = {te:.5f}")
    if a.compare:
        compare(tau, a.compare, g["names"])

    cache.save(a.out, tau, g["dv"], g["z"], inputs=[a.sw, a.subset],
               box_mpc=g["box_mpc"], run=os.path.abspath(a.subset),
               engine="specwizard", uvb=meta.get("tau_source", "unknown"),
               hubble_mode="file", hubble=g["hz"],
               los_names=np.array(g["names"], dtype="S16"), tau_eff_raw=te,
               resampled=("linear" if resampled else "none"),
               specwizard_meta=json.dumps({k: v for k, v in meta.items()
                                           if k != "internal_grid_metadata"}, default=str))
    print(f"written {a.out}")


if __name__ == "__main__":
    main()
