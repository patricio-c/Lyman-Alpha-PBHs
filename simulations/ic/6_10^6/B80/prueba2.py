import h5py, numpy as np
with h5py.File("fct-box-80-1024_ICs_floored.hdf5","r") as f:
    m = f["PartType0"]["Masses"][:]
print("min:", m.min(), " | <floor:", int((m < 9.4445e-05).sum()))
# esperado: min ≈ 9.4445e-05, <floor = 0
