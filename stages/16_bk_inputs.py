#!/usr/bin/env python3
"""
Stage 16 - the two primordial terms of the production FCT spectrum, from the
transfer functions monofonIC was given. The inputs of b(k,z) (tests/t11).

HOW THE FCT TRANSFER FUNCTION WAS BUILT (IC_FCT_generation_CLASS_v4.ipynb)

    delta_X,FCT(k) = delta_X,CDM(k) * f(k),     X = cdm, b
    f(k)^2 = R_b(k) + P_pois(k) / P_cdm,LCDM(k)
    R_b(k) = (k_phys / k_t)^(n_b - n_s)  for k_phys > k_t,  1 below
    k_t = 10 Mpc^-1 (physical), n_b = 2, n_s = 0.967

then every column is rescaled by one constant so that sigma_8 = 0.8116.
So, with r the ratio of the two sigma_8 constants (FCT over CDM),

    P_FCT(k) = r * [ R_b(k) P_CDM(k) + P_pois(k) ]

and the two terms come out of the two files with nothing fitted:

    Delta P_broken(k) = r (R_b(k) - 1) P_CDM(k)
    Delta P_pois(k)   = P_FCT(k) - r R_b(k) P_CDM(k)

r is measured where both extra terms vanish (k < 0.01 h/Mpc).

WHAT IT REPORTS

  - r, and the residual of the decomposition at low k (must be ~0);
  - Delta P_pois at several k and its log slope: if it is white noise, the
    slope is 0 and A_P is a single number;
  - Delta P_broken at several k and its log slope at high k. The broken
    index n_b = 2 is PRIMORDIAL. In P3D the term is P_CDM (k/k_t)^(2-n_s),
    and with T(k) ~ ln k / k^2 it falls roughly as k^-2 ln^2 k. It is NOT
    A_b k^n_b with n_b = 2, which is what tests/t11 assumes;
  - the linear Delta P1D each term feeds into the flux at z = 3,
    (1/2pi) int_kpar^kcut k Delta P dk, for kcut = 20, 40, 80 h/Mpc, so the
    sensitivity to the cut-off is measured rather than assumed;
  - A_P at z = 200, 3 and 0 (linear growth, radiation included).

Units: k in h/Mpc, P in (Mpc/h)^3 (t11: --units hmpc).
"""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp

ICB = "/data/contrib/pad_140/pcolazo/IC_lyman_alpha/tf_z"
h, A_s, n_s, k_p = 0.681, 2.0993736148e-09, 0.967, 0.05
k_t, n_b = 10.0, 2.0                          # Mpc^-1 physical, primordial index
Om, Ob, Or, OL = 0.2560109 + 0.0486 + 0.00138908, 0.0486, 7.79165e-05, 0.693922
Z_IC = 200.0
HZ3 = 306.3077                                 # km/s/Mpc, Cosmology/H at z = 3
trapz = getattr(np, "trapezoid", None) or np.trapz


def pk_from_tf(path, col=1):
    t = np.loadtxt(path)
    k = t[:, 0]
    kph = k * h
    P = 2 * np.pi**2 * kph * A_s * (kph / k_p) ** (n_s - 1) * h**3 * t[:, col] ** 2
    return k, P


def growth(z_out):
    """Linear growth D(a) for matter + radiation + Lambda, normalised D(1) = 1."""
    def E(a):
        return np.sqrt(Or / a**4 + Om / a**3 + OL)

    def rhs(lna, y):
        a = np.exp(lna)
        e = E(a)
        dlnE = (-4 * Or / a**4 - 3 * Om / a**3) / (2 * e**2)
        om_a = Om / a**3 / e**2
        D, dD = y
        return [dD, -(2 + dlnE) * dD + 1.5 * om_a * D]

    a0 = 1e-5                      # deep in radiation: growing mode ~ ln a, set D' = D
    sol = solve_ivp(rhs, [np.log(a0), 0.0], [1.0, 1.0], dense_output=True,
                    rtol=1e-9, atol=1e-12)
    D1 = sol.sol(0.0)[0]
    return {z: float(sol.sol(np.log(1 / (1 + z)))[0] / D1) for z in z_out}


def logslope(k, y, k1, k2):
    s = (k > k1) & (k < k2) & (y > 0)
    if s.sum() < 3:                       # term absent in this model
        return float("nan")
    return float(np.polyfit(np.log(k[s]), np.log(y[s]), 1)[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cdm", default=f"{ICB}/tf_200_v_cdm_CLASS.csv")
    ap.add_argument("--fct", default=f"{ICB}/tf_200_v_fct_CLASS.csv")
    ap.add_argument("--col", type=int, default=1, help="1 = cdm, 2 = baryons, 6 = total")
    ap.add_argument("--out", default="figures/bk_inputs")
    ap.add_argument("--nb", type=float, default=n_b,
                    help="primordial index above k_t (default 2.0, fct40)")
    ap.add_argument("--kt", type=float, default=k_t,
                    help="break scale, Mpc^-1 physical (default 10, fct40)")
    ap.add_argument("--broken-from-tf", action="store_true",
                    help="model has ONLY a broken term (grid NB_*): take it straight from "
                         "the TFs, dP_broken = P_mod - r P_CDM, dP_pois = 0. The analytic "
                         "R_b with the grid's (k_piv, n_b) leaves 5-100%% residuals on those TFs")
    ap.add_argument("--no-broken", action="store_true",
                    help="model has no broken term (grid poisson_*): R_b = 1")
    a = ap.parse_args()
    nb_, kt_ = a.nb, a.kt

    k, Pc = pk_from_tf(a.cdm, a.col)
    k2, Pf = pk_from_tf(a.fct, a.col)
    assert np.allclose(k, k2)
    kph = k * h
    Rb = np.ones_like(kph) if a.no_broken else np.where(kph > kt_, (kph / kt_) ** (nb_ - n_s), 1.0)
    bt = "none" if a.no_broken else f"n_b = {nb_:g}, k_t = {kt_:g} Mpc^-1"
    print(f"model: {a.fct}   broken term: {bt}")

    r = float(np.median((Pf / Pc)[k < 0.01]))
    dPb = r * (Rb - 1) * Pc
    dPp = Pf - r * Rb * Pc
    if a.broken_from_tf:
        resid_rb = float(np.median(np.abs(dPp[(k > 0.5) & (k < 200)]) /
                                   np.abs(Pf - r * Pc)[(k > 0.5) & (k < 200)]))
        print(f"broken term from the TFs; the analytic R_b would leave a median "
              f"{resid_rb:.2e} of the excess unexplained")
        dPb = Pf - r * Pc
        dPp = np.zeros_like(Pf)
    resid_low = float(np.max(np.abs(dPp[k < 0.01] / Pf[k < 0.01])))

    D = growth([Z_IC, 3.0, 2.2, 4.0, 0.0])
    g3 = (D[3.0] / D[Z_IC]) ** 2

    kk = [0.1, 1, 5, 10, 20, 40, 80, 200]
    print(f"r (sigma8 constants FCT/CDM, k<0.01) = {r:.6f}")
    print(f"decomposition residual at k<0.01: max |dP_pois/P_FCT| = {resid_low:.2e}")
    print(f"growth D(z)/D(0): " + ", ".join(f"z={z:g}: {v:.5e}" for z, v in D.items()))
    print("\n   k[h/Mpc]   P_CDM        dP_broken     dP_pois       (z = 200, (Mpc/h)^3)")
    for q in kk:
        i = np.argmin(abs(k - q))
        print(f"   {k[i]:8.3f}  {Pc[i]:.4e}  {dPb[i]:.4e}  {dPp[i]:.4e}")

    sl_p = {f"{lo}-{hi}": logslope(k, dPp, lo, hi) for lo, hi in ((0.5, 5), (5, 30), (30, 200))}
    sl_b = {f"{lo}-{hi}": logslope(k, dPb, lo, hi) for lo, hi in ((20, 60), (60, 200), (200, 900))}
    print(f"\nlog slope dP_pois : {sl_p}   (0 = white noise)")
    print(f"log slope dP_broken: {sl_b}")

    wn = (k > 0.5) & (k < 200)
    A_P_200 = float(np.median(dPp[wn]))
    spread = float(np.percentile(dPp[wn], 84) / np.percentile(dPp[wn], 16))
    A_P = {z: A_P_200 * (D[z] / D[Z_IC]) ** 2 for z in (Z_IC, 4.0, 3.0, 2.2, 0.0)}
    print(f"\nA_P (median dP_pois, 0.5-200 h/Mpc), (Mpc/h)^3: "
          + ", ".join(f"z={z:g}: {v:.4e}" for z, v in A_P.items())
          + f"   [84/16 spread {spread:.3f}]")

    # what each term feeds into P1D at z = 3, linear
    kpar_skm = [0.001, 0.003, 0.01, 0.03]
    kpar = [q * HZ3 / 4.0 / h for q in kpar_skm]               # h/Mpc
    conv = HZ3 / 4.0 / h                                       # (Mpc/h) -> km/s for P1D
    print("\nlinear Delta P1D at z = 3 [km/s], (1/2pi) int_kpar^kcut k dP dk:")
    print("   kcut   term      " + "  ".join(f"{q:>8g}" for q in kpar_skm) + "   (k_par, s/km)")
    table = {}
    for kc in (20, 40, 80):
        for name, dP in (("broken", dPb), ("pois", dPp), ("CDM", Pc)):
            row = []
            for kp_ in kpar:
                s = (k >= kp_) & (k <= kc)
                row.append(trapz(k[s] * dP[s], k[s]) / (2 * np.pi) * g3 * conv)
            table[f"{name}_kcut{kc}"] = row
            print(f"   {kc:4d}   {name:7s} " + "  ".join(f"{v:8.3f}" for v in row))
    for name in ("broken", "pois"):
        r40, r80 = table[f"{name}_kcut40"][1], table[f"{name}_kcut80"][1]
        print(f"   d ln(Delta P1D)/d ln kcut, 40->80, k_par=0.003: {name} "
              f"{np.log(r80 / r40) / np.log(2):.3f}")

    out = dict(r=r, resid_low=resid_low, growth=D, A_P_hmpc3=A_P,
               A_P_spread_84_16=spread, slope_pois=sl_p, slope_broken=sl_b,
               dP1D_z3_kms=table, kpar_skm=kpar_skm, units="k h/Mpc, P (Mpc/h)^3",
               cdm=a.cdm, fct=a.fct, col=a.col)
    with open(a.out + ".json", "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    np.savetxt(a.out + ".txt", np.column_stack([k, Pc, Pf, dPb, dPp]),
               header="z=200  k[h/Mpc] P_CDM P_FCT dP_broken dP_pois   ((Mpc/h)^3)")
    # the same at z = 0, scaled with THIS growth (radiation included): the
    # input of tests/t11 --broken-table with --z-ref 0. common.units has no
    # radiation and would give a D^2(3)/D^2(200) 6.7% too large.
    g0 = (D[0.0] / D[Z_IC]) ** 2
    np.savetxt(a.out + "_z0.txt", np.column_stack([k, dPb * g0, dPp * g0]),
               header="z=0  k[h/Mpc] dP_broken dP_pois   ((Mpc/h)^3, linear, from z=200 with radiation)")
    print(f"\nwritten {a.out}.json, .txt and _z0.txt")


if __name__ == "__main__":
    main()
