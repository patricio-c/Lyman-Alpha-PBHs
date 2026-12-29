#!/bin/bash
# verifica que cada IC exista, tenga el N correcto y masas positivas
for d in NB_* poisson_*; do
  f=$(ls "$d"/IC_*.hdf5 2>/dev/null | head -1)
  if [[ -z "$f" ]]; then printf "  %-12s SIN IC\n" "$d"; continue; fi
  python3 - "$d" "$f" << 'PY'
import sys, h5py, numpy as np
d, f = sys.argv[1], sys.argv[2]
with h5py.File(f) as h:
    n = h['Header'].attrs['NumPart_Total']
    out = [f"N_dm={n[1]:>12d}  N_gas={n[0]:>12d}"]
    for pt, nm in ((0,'gas'), (1,'dm')):
        k = f'PartType{pt}/Masses'
        if k in h:
            mm = h[k][:]
            neg = int((mm <= 0).sum())
            out.append(f"{nm}: m=[{mm.min():.3e},{mm.max():.3e}]" + (f"  NEG={neg}" if neg else ""))
    print(f"  {d:<12} " + "  ".join(out))
PY
done
