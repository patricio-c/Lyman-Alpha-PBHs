"""Flux response to the surrounding matter (gasmap/flux_env_z*.npz, from tools/flux_env.py)."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
Z = ("3.0", "2.2")
D = {z: np.load(f"gasmap/flux_env_z{z}.npz") for z in Z}
# column 1-2: flux contrast in the slab, column 3: FCT - LCDM
fig, ax = plt.subplots(2, 3, figsize=(13, 8), constrained_layout=True)
for i, z in enumerate(Z):
    d = D[z]; m = d["dm_R5"].T
    f = [d[f"F_{r}_R5"].T for r in ("cdm40", "fct40")]
    v = max(np.abs(x - d_).max() for x, d_ in ((f[0], np.exp(-d["target"])), (f[1], np.exp(-d["target"]))))
    c = float(np.exp(-d["target"]))
    for j, t in enumerate((r"$\Lambda$CDM", "FCT")):
        im = ax[i, j].imshow(f[j], origin="lower", extent=[0, 40, 0, 40], cmap="PuOr", norm=TwoSlopeNorm(c, c - v, c + v))
        ax[i, j].set_title(f"{t} flux, z = {z}, rms {f[j].std():.3f}", fontsize=11)
    fig.colorbar(im, ax=ax[i, :2], label="F (same mean in both)", shrink=0.85)
    q = f[1] - f[0]; w = np.abs(q).max()
    im = ax[i, 2].imshow(q, origin="lower", extent=[0, 40, 0, 40], cmap="RdBu", norm=TwoSlopeNorm(0, -w, w))
    ax[i, 2].set_title(r"F(FCT) $-$ F($\Lambda$CDM)", fontsize=11); fig.colorbar(im, ax=ax[i, 2], shrink=0.85)
    for a in ax[i]:
        a.contour(m, levels=[0], colors="k", linewidths=0.9, extent=[0, 40, 0, 40])
        a.set_xlabel(r"x [Mpc/$h$]"); a.set_ylabel(r"y [Mpc/$h$]")
fig.suptitle(r"Transmitted flux, same slab, smoothed at R = 5 Mpc/$h$ (black: mean matter density)")
fig.savefig("gasmap/flux_maps.png", dpi=110)
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.3), constrained_layout=True)
for a, z in zip(ax, Z):
    q = D[z]["dec_R2"]
    a.plot(q[:, 0], q[:, 1], "o-", color="k", label=r"$\Lambda$CDM")
    a.plot(q[:, 0], q[:, 3], "s-", color="C3", label="FCT, rescaled to the same mean flux")
    a.plot(q[:, 0], q[:, 4], "s:", color="C3", alpha=0.6, label="FCT, not rescaled")
    a.set_title(f"z = {z}"); a.set_xlabel(r"matter overdensity $\delta_m$ (R = 2 Mpc/$h$)"); a.set_ylabel("mean flux F"); a.grid(alpha=0.25)
ax[0].legend(fontsize=9)
fig.savefig("gasmap/flux_vs_density.png", dpi=120)
