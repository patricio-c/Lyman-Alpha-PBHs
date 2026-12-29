import shutil, h5py, numpy as np

SRC   = "IC_N1024B080_200_sc_fixmass.hdf5"
DST   = "fct-box-80-1024_ICs_floored.hdf5"
FLOOR_FRAC = 0.10          # 0.10*mediana; deja los 49 justo en el piso

shutil.copy(SRC, DST)      # NUNCA tocar la IC original

with h5py.File(DST, "r+") as f:
    M   = f["PartType0"]["Masses"]
    m   = M[:]
    med = np.median(m)
    floor = FLOOR_FRAC * med
    bad = m < floor
    print(f"floreando {int(bad.sum())} partículas → {floor:.4e}")
    m[bad] = floor
    M[...] = m             # reescritura in-place, mismo dataset
