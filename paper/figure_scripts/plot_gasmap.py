"""Gas maps from gasmap/gasmap_fct_z*.npz (written on Clementina by tools/gas_maps.py).
Contrast is relative to each model's own slab mean; the ratio map is divided by the
box-wide ratio, so blue = kept more gas than average, red = lost more than average."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm

GLOBAL = {3: 0.513 / 0.862, 2: 0.495 / 0.811}      # gas left FCT / LCDM, from the job log
for z in (3, 2):
    d = np.load(f"gasmap/gasmap_fct_z{z}.npz")
    fig, ax = plt.subplots(3, 3, figsize=(12.5, 11.6), constrained_layout=True)
    for i, R in enumerate(("0", "2", "5")):
        gr, gt, mr = (d[f"map_R{R}_{q}"].T for q in ("gr", "gt", "mr"))
        cr, ct = gr / gr.mean(), gt / gt.mean()
        if R == "0":
            norm = LogNorm(0.15, 8)
        else:
            a = np.abs(np.r_[cr.ravel(), ct.ravel()] - 1).max()
            norm = TwoSlopeNorm(1, 1 - a, 1 + a)
        cmap = "magma" if R == "0" else "PuOr_r"
        for j, (f, t) in enumerate(((cr, r"$\Lambda$CDM"), (ct, "FCT"))):
            im = ax[i, j].imshow(f, origin="lower", extent=[0, 40, 0, 40], norm=norm, cmap=cmap)
            lab = "no smoothing" if R == "0" else rf"R = {R} Mpc/$h$, rms {f.std():.3f}"
            ax[i, j].set_title(f"{t} gas, {lab}", fontsize=10)
        fig.colorbar(im, ax=ax[i, :2], label=r"$\rho_{\rm gas}/\langle\rho_{\rm gas}\rangle$ (own mean)", shrink=0.85)
        rel = gt / gr / GLOBAL[z]
        v = 0.5 if R == "0" else np.abs(rel - 1).max()
        im = ax[i, 2].imshow(rel, origin="lower", extent=[0, 40, 0, 40], cmap="RdBu", norm=TwoSlopeNorm(1, 1 - v, 1 + v))
        if R != "0":
            ax[i, 2].contour(mr, levels=[1], colors="k", linewidths=0.8, extent=[0, 40, 0, 40])
        ax[i, 2].set_title(rf"gas FCT/$\Lambda$CDM $\div$ box average ({GLOBAL[z]:.2f})", fontsize=10)
        fig.colorbar(im, ax=ax[i, 2], shrink=0.85)
    for a_ in ax.ravel():
        a_.set_xlabel(r"x [Mpc/$h$]"); a_.set_ylabel(r"y [Mpc/$h$]")
    fig.suptitle(rf"z = {z}, same 5.2 Mpc/$h$ slab through the densest region (black: mean matter density)")
    fig.savefig(f"gasmap/gasmap_z{z}_contrast.png", dpi=110)
