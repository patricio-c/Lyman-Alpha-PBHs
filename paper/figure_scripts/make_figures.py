#!/usr/bin/env python3
"""Figures for the Lya / extra small-scale power paper draft.

Every number is read from files produced by the Lyman-Alpha-PBHs pipeline on
Clementina and copied into ./data (stage 10 P1D ratio tables, stage 14
SWIFT spectra, stage 15 extra power, t11 b(k), SWIFT statistics.txt).
Nothing is fitted or generated here.

    python make_figures.py      -> figures/fig*.pdf
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)

C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
INK2, GRID = "#52514e", "#d9d8d4"
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.bbox": "tight"})
COL1, COL2 = 3.5, 7.2   # A&A column / page width, inches


def p1d(name):
    rows = []
    for l in open(os.path.join(D, f"dp1d_{name}.txt")):
        p = l.split()
        if len(p) == 8:
            try:
                rows.append([float(x) for x in p])
            except ValueError:
                pass
    r = np.array(rows)
    return r[:, 0], r[:, 6], r[:, 7]


def lowk(name, n=4):
    _, q, e = p1d(name)
    w = 1 / e[:n] ** 2
    return (q[:n] * w).sum() / w.sum(), w.sum() ** -0.5


def curve(ax, name, label, color, ls="-", mk="o", shift=1.0):
    k, q, e = p1d(name)
    ax.errorbar(k * shift, q, e, color=color, ls=ls, lw=1.3, marker=mk, ms=3,
                elinewidth=0.8, label=label)


def kaxis(ax):
    ax.set_xscale("log")
    ax.axhline(1, color=INK2, lw=0.7)
    ax.grid(True, color=GRID, lw=0.4)
    ax.set_xlabel(r"$k\ [\mathrm{s\,km^{-1}}]$")


# ---------------------------------------------------------------- Fig. 1
fig, ax = plt.subplots(figsize=(COL1, 2.8))
curve(ax, "cdm40__fct40_z4.0_n1500_s1", r"$z=4$", C[0], shift=0.97)
curve(ax, "cdm40__fct40_z3.0_n1500_s1", r"$z=3$", C[1])
for i in range(2, 7):
    k, q, _ = p1d(f"cdm40__fct40_z3.0_n1500_s{i}")
    ax.plot(k, q, color=C[1], lw=0.6, alpha=0.6, label=r"$z=3$, other draws" if i == 2 else None)
curve(ax, "cdm40__fct40_z2.2_n1500_s1", r"$z=2.2$", C[2], shift=1.06)
kaxis(ax)
ax.set_ylim(0.6, 1.6)
ax.set_ylabel(r"$P_{\rm 1D}^{\rm FCT}/P_{\rm 1D}^{\rm CDM}$")
ax.legend(frameon=False, loc="upper left")
fig.savefig(os.path.join(OUT, "fig1_p1d_ratio.pdf"))

# ---------------------------------------------------------------- Fig. 2
fig, ax = plt.subplots(1, 2, figsize=(COL2, 2.7))
for name, lab, col, ls in (("cdm40", "CDM", C[0], "-"), ("fct40", "FCT", C[1], "-"),
                           ("lr_cdm", r"CDM, $m_{\rm gas}\times8$", C[0], "--"),
                           ("lr_fct", r"FCT, $m_{\rm gas}\times8$", C[1], "--")):
    s = np.loadtxt(os.path.join(D, f"stats_{name}.txt"))
    z, f = s[:, 3], s[:, 5] / s[:, 4]
    m = z < 20
    ax[0].plot(z[m], 100 * (1 - f[m] / f[0]), color=col, ls=ls, lw=1.4, label=lab)
ax[0].set_xlabel(r"$z$")
ax[0].set_ylabel("gas converted [%]")
ax[0].set_xlim(12, 2)
ax[0].grid(True, color=GRID, lw=0.4)
ax[0].legend(frameon=False)

hdr = None
rows = []
for l in open(os.path.join(D, "swift_spectra_suite.txt")):
    if l.startswith("#"):
        continue
    p = l.rstrip("\n").split("\t")
    if hdr is None:
        hdr = p
        continue
    rows.append(p)
iD = hdr.index("D_0.15")
for (ref, test), lab, col, ls in ((("cdm40", "fct40"), "fiducial", C[1], "-"),
                                  (("lr_zreio75_cdm", "lr_zreio75_fct"), r"$m_{\rm gas}\times8$", C[1], "--")):
    zz = np.array([float(r[2]) for r in rows if r[0] == ref and r[1] == test])
    dd = np.array([float(r[iD]) for r in rows if r[0] == ref and r[1] == test])
    m = zz < 20
    ax[1].plot(zz[m], dd[m], color=col, ls=ls, lw=1.4, marker="o", ms=2.5, label=lab)
ax[1].axhline(1, color=INK2, lw=0.7)
ax[1].set_xlim(12, 2)
ax[1].set_xlabel(r"$z$")
ax[1].set_ylabel(r"$D(k=0.15\,\mathrm{Mpc^{-1}})$")
ax[1].grid(True, color=GRID, lw=0.4)
ax[1].legend(frameon=False, loc="lower right")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig2_gas_depletion.pdf"))

# ---------------------------------------------------------------- Fig. 3
fig, ax = plt.subplots(1, 2, figsize=(COL2, 2.8))
a = ax[0]
curve(a, "lr_zreio75_cdm__lr_zreio75_fct_z3.0_n1500_s1", r"fiducial ($z_{\rm reio}=7.5$)", C[1])
curve(a, "lr_zreio6_cdm__lr_zreio6_fct_z3.0_n1500_s1", r"$z_{\rm reio}=6$", C[0], shift=0.96)
curve(a, "lr_zreio9_cdm__lr_zreio9_fct_z3.0_n1500_s1", r"$z_{\rm reio}=9$", C[2], shift=0.98)
curve(a, "lr_delta_cdm__lr_delta_fct_z3.0_n1500_s1", r"$\Delta_{\rm th}=3000$", C[3], ls="--", mk="s", shift=1.02)
curve(a, "lr_a_cdm__lr_a_fct_z3.0_n1500_s1", r"$80\,h^{-1}$Mpc box", C[6], ls=":", mk="^", shift=1.04)
kaxis(a)
a.set_ylim(0.6, 2.2)
a.set_ylabel(r"$P_{\rm 1D}^{\rm FCT}/P_{\rm 1D}^{\rm CDM}$")
a.legend(frameon=False, loc="upper left")
a = ax[1]
curve(a, "lr_zreio75_cdm__lr_zreio6_cdm_z3.0_n1500_s1", r"CDM, $z_{\rm reio}=6$", C[0], shift=0.96)
curve(a, "lr_zreio75_cdm__lr_zreio9_cdm_z3.0_n1500_s1", r"CDM, $z_{\rm reio}=9$", C[2], shift=0.98)
curve(a, "lr_zreio75_cdm__lr_delta_cdm_z3.0_n1500_s1", r"CDM, $\Delta_{\rm th}=3000$", C[3])
curve(a, "lr_zreio75_fct__lr_zreio6_fct_z3.0_n1500_s1", r"FCT, $z_{\rm reio}=6$", C[0], ls="--", mk="s", shift=1.02)
curve(a, "lr_zreio75_fct__lr_zreio9_fct_z3.0_n1500_s1", r"FCT, $z_{\rm reio}=9$", C[2], ls="--", mk="s", shift=1.04)
curve(a, "lr_zreio75_fct__lr_delta_fct_z3.0_n1500_s1", r"FCT, $\Delta_{\rm th}=3000$", C[3], ls="--", mk="s", shift=1.06)
kaxis(a)
a.set_ylim(0.85, 1.15)
a.set_ylabel("ratio to the fiducial run")
a.legend(frameon=False, loc="lower left", ncol=2)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig3_robustness.pdf"))

# ---------------------------------------------------------------- Fig. 4
# Grid against the resolution-matched CDM anchor (CDM_sc, same 8.0e5 gas mass).
# FCT is shown against cdm40 (6.4e6 gas mass), its own matched reference.
ep = {}
for l in open(os.path.join(D, "extra_power.txt")):
    if l.startswith(("#", "model")):
        continue
    p = l.split("\t")
    ep[p[0]] = float(p[10])          # dA_lnk_com
Dg = {}
hdr = None
for l in open(os.path.join(D, "swift_spectra_grid_vs_CDM_sc.txt")):
    if l.startswith("#"):
        continue
    p = l.rstrip("\n").split("\t")
    if hdr is None:
        hdr = p
        continue
    if p[0] == "CDM_sc" and float(p[2]) == 3.0:
        Dg[p[1]] = float(p[hdr.index("D_0.15")])
Dfct = [float(r[iD]) for r in rows if r[0] == "cdm40" and r[1] == "fct40" and float(r[2]) == 3.0][0]
fig, ax = plt.subplots(1, 2, figsize=(COL2, 2.8), sharey=True)
for grp, col, lab in (("NB", C[0], "broken spectrum"), ("poisson", C[1], u"Poisson term only")):
    names = [f"{grp}_{i}" for i in range(1, 7)]
    m = np.array([lowk(f"CDM_sc__{n}_z3.0_n1500_s1") for n in names])
    ax[0].errorbar([ep[n] for n in names], m[:, 0], m[:, 1], color=col, ls="none", marker="o", ms=4, label=lab)
    ax[1].errorbar([Dg[n] for n in names], m[:, 0], m[:, 1], color=col, ls="none", marker="o", ms=4, label=lab)
f, e = lowk("cdm40__fct40_z3.0_n1500_s1")
ax[0].errorbar([ep["FCT_b40"]], [f], [e], color=C[2], marker="D", ms=5, ls="none", label=r"FCT ($m_{\rm gas}\times8$)")
ax[1].errorbar([Dfct], [f], [e], color=C[2], marker="D", ms=5, ls="none", label=r"FCT ($m_{\rm gas}\times8$)")
for a in ax:
    a.axhline(1, color=INK2, lw=0.7)
    a.grid(True, color=GRID, lw=0.4)
ax[0].set_xscale("log")
ax[0].set_xlabel(r"$\int (P/P_{{\rm CDM}}-1)\,d\ln k$")
ax[1].set_xlabel(r"$D(k=0.15\,\mathrm{Mpc^{-1}})$")
ax[1].axvline(1, color=INK2, lw=0.7)
ax[0].set_ylabel(r"$P_{\rm 1D}/P_{\rm 1D}^{{\rm CDM}}$, large scales")
ax[0].legend(frameon=False, loc="lower left")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig4_extra_power.pdf"))

# ---------------------------------------------------------------- Fig. 5
fig, ax = plt.subplots(figsize=(COL1, 2.8))
for fn, lab, col, mk in (("t11_newpair_z4.0_s1_kmeas_data.npz", r"$z=4$", C[0], "o"),
                         ("t11_newpair_z3.0_s1_kmeas_data.npz", r"$z=3$", C[1], "o"),
                         ("t11_newpair_z3.0_s2_kmeas_data.npz", r"$z=3$, second sample", C[1], "s"),
                         ("t11_newpair_z2.2_s1_kmeas_data.npz", r"$z=2.2$", C[2], "o")):
    d = np.load(os.path.join(D, fn))
    ax.errorbar(d["z0_k_mpc"], d["z0_bk"], d["z0_e_bk"], color=col, marker=mk, ms=3,
                lw=1.2, elinewidth=0.8, label=lab)
ax.axhline(0, color=INK2, lw=0.7)
ax.set_xscale("log")
ax.set_yscale("symlog", linthresh=1e-3)
ax.grid(True, color=GRID, lw=0.4)
ax.set_xlabel(r"$k\ [\mathrm{Mpc^{-1}}]$")
ax.set_ylabel(r"$b(k)=\Delta P_{\rm 1D}^{\rm sim}/\Delta P_{\rm 1D}^{\rm lin}$")
ax.legend(frameon=False, loc="upper left")
fig.savefig(os.path.join(OUT, "fig5_bias.pdf"))
# ---------------------------------------------------------------- Fig. 6
# Mean flux against the surrounding matter (tools/flux_env.py, R = 2 Mpc/h).
fig, ax = plt.subplots(1, 2, figsize=(COL2, 2.7))
for a, z in zip(ax, ("3.0", "2.2")):
    q = np.load(os.path.join(HERE, "gasmap", f"flux_env_z{z}.npz"))["dec_R2"]
    a.plot(q[:, 0], q[:, 1], "o-", color=C[0], ms=3, lw=1.3, label="CDM")
    a.plot(q[:, 0], q[:, 3], "s-", color=C[1], ms=3, lw=1.3, label="FCT, same mean flux")
    a.plot(q[:, 0], q[:, 4], "s:", color=C[1], ms=3, lw=1, alpha=0.7, label="FCT, not rescaled")
    a.set_title(f"$z={float(z):g}$", fontsize=9)
    a.set_xlabel(r"$\delta_{\rm m}$ ($R=2\,h^{-1}$Mpc)")
    a.set_ylabel("mean transmitted flux")
    a.grid(True, color=GRID, lw=0.4)
ax[0].legend(frameon=False)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig6_flux_response.pdf"))

# ---------------------------------------------------------------- Fig. 7
R = [l.split() for l in open(os.path.join(D, "resolution_scheme.txt")) if not l.startswith("#")]
fig, ax = plt.subplots(figsize=(COL1, 2.8))
for mod, col, mk in (("FCT", C[1], "o"), ("NB_4", C[0], "s")):
    for sch, ls, fc, sh in (("norm", "-", col, 0.97), ("plain", "--", "white", 1.03)):
        v = np.array([[float(x) for x in (r[1], r[3], r[4])] for r in R if r[0] == mod and r[2] == sch])
        ax.errorbar(v[:, 0] * sh, v[:, 1], v[:, 2], color=col, ls=ls, marker=mk, mfc=fc, ms=4, lw=1.2,
                    label=mod.replace("_", r"\_" if plt.rcParams["text.usetex"] else "_") + (", normalised" if sch == "norm" else ", plain"))
ax.axhline(1, color=INK2, lw=0.7)
ax.set_xscale("log")
ax.set_xlim(1e8, 3e5)
ax.set_ylim(0.74, 1.02)
ax.grid(True, color=GRID, lw=0.4)
ax.set_xlabel(r"$m_{\rm gas}\ [h^{-1}M_\odot]$")
ax.set_ylabel(r"$P_{\rm 1D}/P_{\rm 1D}^{\rm CDM}$, large scales")
ax.legend(frameon=False, loc="lower right")
fig.savefig(os.path.join(OUT, "fig7_resolution.pdf"))
print("written", sorted(os.listdir(OUT)))
