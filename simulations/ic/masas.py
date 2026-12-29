import numpy as np, h5py
import matplotlib.pyplot as plt

base  = "6_10^6/B80"
files = {
    "orig":    f"{base}/IC_N1024B080_200_sc.hdf5",
    "fixmass": f"{base}/IC_N1024B080_200_sc_fixmass.hdf5",
}
chunk  = 50_000_000
nbins  = 500
lo, hi = -1.1e-4, 2.6e-4          # cubre desde el min negativo hasta el max
edges  = np.linspace(lo, hi, nbins + 1)
cent   = 0.5 * (edges[:-1] + edges[1:])

hists = {}
for tag, path in files.items():
    h = np.zeros(nbins, dtype=np.int64)
    n_neg, s_neg = 0, 0.0
    with h5py.File(path, "r") as f:
        d = f["PartType0/Masses"]; n = d.shape[0]
        for i0 in range(0, n, chunk):
            m = d[i0:min(i0 + chunk, n)].astype(np.float64)
            h += np.histogram(m, bins=edges)[0]
            neg = m <= 0
            n_neg += int(neg.sum()); s_neg += float(m[neg].sum())
    hists[tag] = h
    print(f"{tag:8s}: N(m<=0)={n_neg:,}   masa en cola neg = {s_neg:.3e}")

plt.figure(figsize=(8, 5))
for tag in files:
    plt.step(cent, np.maximum(hists[tag], 0.1), where="mid", lw=1.3, label=tag)
plt.axvline(0,         ls=":",  c="r", lw=1, label="m = 0  (δ_b = −1)")
plt.axvline(8.040e-05, ls="--", c="k", lw=1, label="media (relleno)")
plt.yscale("log")
plt.xlabel("m_b [unidades sim]"); plt.ylabel("N partículas")
plt.title("Histograma de masa de bariones — orig vs fixmass")
plt.legend(); plt.tight_layout()
plt.savefig(f"{base}/analise/mass_hist_b_compare.png", dpi=120)
print("guardado: mass_hist_b_compare.png")
