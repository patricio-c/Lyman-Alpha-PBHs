#!/usr/bin/env python3
"""
Two checks on the FCT/CDM large-scale deficit, on existing stage 01 caches.

1. MEAN-FLUX RESCALING. Stage 10 rescales both runs to the reference CDM raw
   tau_eff. The constant applied to FCT grows from 1.07 (z=3) to 1.45 (z=2.2),
   so part of the z trend of the deficit could be the rescaling. Here the
   ratio is also given with NO rescaling (A = 1 for both).

2. STRONG ABSORBERS. Our tau includes Voigt damping wings (legacy
   swift_extract.voigt_hjerting), so DLAs add large-scale power. An absorber is
   a contiguous run of pixels with raw tau > TAU_EDGE; its column density is
   N_HI = 7.44e11 cm^-2 * int tau dv[km/s] (Lya, f = 0.4164). Sightlines with
   an absorber above N_cut are dropped (DLA 1e20, LLS 1.6e17), the CDM target
   tau_eff is recomputed on what remains, and the ratio is redone.

Low-k = ratio of the band-summed P1D over 0.0014 <= k <= 0.0056 s/km (the band
of the paper); error from 300 bootstrap resamples of sightlines (unpaired).
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from common import cache, p1d  # noqa: E402

NCONST = 7.44e11      # cm^-2 per (km/s) of integrated Lya tau
TAU_EDGE = 1.0


def per_los_power(tau, dv, A):
    F = np.exp(-A * tau)
    d = F / F.mean() - 1.0
    fk = np.fft.rfft(d, axis=-1) * dv
    Pk = (fk.real ** 2 + fk.imag ** 2) / (tau.shape[1] * dv)
    k = 2 * np.pi * np.fft.rfftfreq(tau.shape[1], d=dv)
    return k, Pk


def max_column(tau, dv):
    """Max N_HI of contiguous tau > TAU_EDGE runs, per sightline (periodic)."""
    out = np.zeros(len(tau))
    for i, t in enumerate(tau):
        m = t > TAU_EDGE
        if not m.any():
            continue
        if m.all():
            out[i] = NCONST * t.sum() * dv
            continue
        sh = int(np.argmin(m))            # start outside an absorber
        t, m = np.roll(t, -sh), np.roll(m, -sh)
        edges = np.flatnonzero(np.diff(np.r_[0, m.astype(int), 0]))
        for a, b in zip(edges[::2], edges[1::2]):
            out[i] = max(out[i], NCONST * t[a:b].sum() * dv)
    return out


def lowk(kc, Pc, Pf, band, rng, nb=300):
    s = (kc >= band[0]) & (kc <= band[1])
    r0 = Pf[:, s].mean(0).sum() / Pc[:, s].mean(0).sum()
    bs = []
    for _ in range(nb):
        ic = rng.integers(0, len(Pc), len(Pc))
        jf = rng.integers(0, len(Pf), len(Pf))
        bs.append(Pf[jf][:, s].mean(0).sum() / Pc[ic][:, s].mean(0).sum())
    return float(r0), float(np.std(bs))


def ratio(tc, tf, dv, target, rng, band, rescale=True):
    Ac = p1d.solve_A(tc, target) if rescale else 1.0
    Af = p1d.solve_A(tf, target) if rescale else 1.0
    kc, Pc = per_los_power(tc, dv, Ac)
    _, Pf = per_los_power(tf, dv, Af)
    r, e = lowk(kc, Pc, Pf, band, rng)
    return r, e, Ac, Af


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", nargs="+", default=[
        "cdm40_z4.0_n1500_s1:fct40_z4.0_n1500_s1",
        "cdm40_z3.0_n1500_s1:fct40_z3.0_n1500_s1",
        "cdm40_z3.0_n1500_s2:fct40_z3.0_n1500_s2",
        "cdm40_z2.2_n1500_s1:fct40_z2.2_n1500_s1"])
    ap.add_argument("--band", type=float, nargs=2, default=[0.0014, 0.0056])
    ap.add_argument("--out", default="figures/flux_tests.txt")
    a = ap.parse_args()
    rng = np.random.default_rng(20261215)
    rows = []
    for p in a.pairs:
        c, f = (cache.load(f"cache/cache_{x}.npz") for x in p.split(":"))
        tc, tf = c.tau.astype(np.float64), f.tau.astype(np.float64)
        dv, z = float(c.dv), float(c.z)
        target = p1d.tau_eff(tc)
        r1, e1, Ac, Af = ratio(tc, tf, dv, target, rng, a.band)
        r2, e2, _, _ = ratio(tc, tf, dv, target, rng, a.band, rescale=False)
        print(f"{p}  z={z:.1f}")
        print(f"   rescaled to CDM tau_eff {target:.3f} (A_c={Ac:.3f}, A_f={Af:.3f}): "
              f"{r1:.3f} +- {e1:.3f}")
        print(f"   no rescaling (tau_eff FCT raw {p1d.tau_eff(tf):.3f}):            "
              f"{r2:.3f} +- {e2:.3f}")
        rows += [(p, z, "base", 0, 0, r1, e1), (p, z, "norescale", 0, 0, r2, e2)]
        Nc, Nf = max_column(tc, dv), max_column(tf, dv)
        for name, cut in (("DLA", 1e20), ("LLS", 1.6e17)):
            kc_, kf_ = Nc < cut, Nf < cut
            tgt = p1d.tau_eff(tc[kc_])
            r3, e3, _, _ = ratio(tc[kc_], tf[kf_], dv, tgt, rng, a.band)
            print(f"   drop sightlines with an {name} (N>{cut:.1e}): CDM {(~kc_).sum()}, "
                  f"FCT {(~kf_).sum()} of {len(tc)} -> {r3:.3f} +- {e3:.3f}")
            rows.append((p, z, name, int((~kc_).sum()), int((~kf_).sum()), r3, e3))
        sys.stdout.flush()
    with open(a.out, "w") as fh:
        fh.write("# tools/flux_tests.py: pair z test n_drop_cdm n_drop_fct lowk_ratio err\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("written", a.out)


if __name__ == "__main__":
    main()
