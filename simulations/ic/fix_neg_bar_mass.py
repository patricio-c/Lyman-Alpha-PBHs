#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
fix_neg_baryon_mass.py
----------------------
Copia un IC de monofonIC y reemplaza las masas de bariones (PartType0) con
m <= 0 por la masa media de los bariones. Pensado para ICs grandes (1024^3):

  - la copia se hace a nivel de filesystem (kernel copy_file_range / sendfile),
    NO se reescribe particula por particula -> rapido y zero-copy donde el FS lo permite.
  - la correccion de /PartType0/Masses se hace IN-PLACE sobre la copia, por chunks,
    asi nunca se carga el array entero (~4-8 GB) en RAM.

Uso tipico (desde IC_lyman_alpha/):
    python3 fix_neg_baryon_mass.py 8_10^5/B40/IC_N1024B040_400_sc.hdf5
    # -> escribe 8_10^5/B40/IC_N1024B040_400_sc_fixmass.hdf5  (el original queda intacto)

Opciones:
    -o / --output      nombre de salida (default: <input>_fixmass.hdf5)
    --part             grupo de particulas a corregir (default: PartType0)
    --chunk            tamano de chunk en nro de particulas (default: 50_000_000)
    --threshold        se reemplaza todo m <= threshold (default: 0.0)
    --mean-mode        'all'      -> media de TODAS las masas (= m_b nominal, lo que
                                     reporta tu Validate_ic.py: mean=8.040e-05)
                       'positive' -> media solo de las masas positivas
                       (default: all)
    --inplace          NO copia: corrige el archivo de entrada directamente
"""

import os
import sys
import time
import shutil
import argparse
import numpy as np
import h5py


def fmt_bytes(n):
    n = float(n)
    for u in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024.0 or u == "TB":
            return f"{n:.2f} {u}"
        n /= 1024.0


def default_output(path):
    root, ext = os.path.splitext(path)
    return f"{root}_fixmass{ext}"


def copy_fs(src, dst):
    """Copia a nivel de filesystem usando shutil (copy_file_range/sendfile en Linux)."""
    size = os.path.getsize(src)
    t0 = time.time()
    shutil.copyfile(src, dst)
    dt = time.time() - t0
    rate = size / dt / 1e6 if dt > 0 else float("inf")
    print(f"  copia lista: {fmt_bytes(size)} en {dt:.1f}s ({rate:.0f} MB/s)")


def compute_mean(dset, chunk, threshold, mean_mode):
    """Pasada 1: estadisticas. Devuelve (fill_value, stats)."""
    n = dset.shape[0]
    sum_all = 0.0       # acumulo en float64 (sumar 1e9 float32 pierde precision)
    sum_pos = 0.0
    n_pos = 0
    n_bad = 0
    min_bad = np.inf
    for i0 in range(0, n, chunk):
        i1 = min(i0 + chunk, n)
        m = dset[i0:i1].astype(np.float64)
        bad = m <= threshold
        nb = int(bad.sum())
        sum_all += m.sum()
        sum_pos += m[~bad].sum()
        n_pos += (m.size - nb)
        n_bad += nb
        if nb:
            min_bad = min(min_bad, float(m[bad].min()))
    mean_all = sum_all / n
    mean_pos = sum_pos / n_pos if n_pos else 0.0
    fill = mean_all if mean_mode == "all" else mean_pos
    stats = dict(n=n, n_bad=n_bad, frac_bad=n_bad / n,
                 mean_all=mean_all, mean_pos=mean_pos,
                 min_bad=(min_bad if n_bad else 0.0),
                 sum_before=sum_all)
    return fill, stats


def apply_fix(dset, chunk, threshold, fill):
    """Pasada 2: reemplaza m <= threshold por fill, IN-PLACE, por chunks."""
    n = dset.shape[0]
    n_fixed = 0
    for i0 in range(0, n, chunk):
        i1 = min(i0 + chunk, n)
        m = dset[i0:i1]                 # dtype nativo del dataset (p.ej. float32)
        bad = m <= threshold
        nb = int(bad.sum())
        if nb:
            m[bad] = fill              # cast automatico al dtype del dataset
            dset[i0:i1] = m            # escritura in-place (misma shape/dtype)
            n_fixed += nb
    return n_fixed


def verify(dset, chunk, threshold):
    """Pasada de verificacion: cuenta masas <= threshold y suma total."""
    n = dset.shape[0]
    sum_after = 0.0
    n_neg = 0
    for i0 in range(0, n, chunk):
        i1 = min(i0 + chunk, n)
        m = dset[i0:i1].astype(np.float64)
        sum_after += m.sum()
        n_neg += int((m <= threshold).sum())
    return sum_after, n_neg


def main():
    ap = argparse.ArgumentParser(
        description="Reemplaza masas de bariones <= 0 por la media en un IC de monofonIC.")
    ap.add_argument("input")
    ap.add_argument("-o", "--output", default=None)
    ap.add_argument("--part", default="PartType0")
    ap.add_argument("--chunk", type=int, default=50_000_000)
    ap.add_argument("--threshold", type=float, default=0.0)
    ap.add_argument("--mean-mode", choices=["all", "positive"], default="all")
    ap.add_argument("--inplace", action="store_true")
    args = ap.parse_args()

    src = args.input
    if not os.path.isfile(src):
        sys.exit(f"ERROR: no existe {src}")

    # --- Copia (o inplace) ---
    if args.inplace:
        dst = src
        print(f"[inplace] corrigiendo directamente: {dst}")
    else:
        dst = args.output or default_output(src)
        if os.path.exists(dst):
            sys.exit(f"ERROR: la salida ya existe, no la piso: {dst}")
        print(f"[1/3] copiando {src}")
        print(f"          -> {dst}  ({fmt_bytes(os.path.getsize(src))})")
        copy_fs(src, dst)

    mass_path = f"{args.part}/Masses"

    # --- Chequeos de estructura ---
    with h5py.File(dst, "r") as f:
        if mass_path not in f:
            sys.exit(f"ERROR: no encuentro {mass_path} en {dst}")
        # Si MassTable[idx] != 0, SWIFT usaria una masa uniforme e ignoraria
        # las masas por particula -> el parche no tendria efecto. Avisamos.
        try:
            mt = f["Header"].attrs["MassTable"]
            idx = int(args.part.replace("PartType", ""))
            if mt[idx] != 0:
                print(f"  AVISO: Header/MassTable[{idx}] = {mt[idx]} != 0. "
                      f"SWIFT podria ignorar /{mass_path}. Revisar.")
        except Exception:
            pass
        dtype = f[mass_path].dtype
        n = f[mass_path].shape[0]
    print(f"[2/3] {mass_path}: N={n:,}  dtype={dtype}")

    # --- Pasada 1: medias ---
    with h5py.File(dst, "r") as f:
        fill, st = compute_mean(f[mass_path], args.chunk, args.threshold, args.mean_mode)
    print(f"        masas <= {args.threshold:g}: {st['n_bad']:,} "
          f"({st['frac_bad']*100:.4f}%)   min = {st['min_bad']:.4e}")
    print(f"        media (todas)     = {st['mean_all']:.6e}")
    print(f"        media (positivas) = {st['mean_pos']:.6e}")
    print(f"        -> relleno con    = {fill:.6e}  (mean-mode={args.mean_mode})")

    if st["n_bad"] == 0:
        print("        nada que corregir. Listo.")
        return

    # --- Pasada 2: fix in-place ---
    t0 = time.time()
    with h5py.File(dst, "r+") as f:
        n_fixed = apply_fix(f[mass_path], args.chunk, args.threshold, fill)
    print(f"[3/3] corregidas {n_fixed:,} particulas in-place en {time.time()-t0:.1f}s")

    # --- Verificacion + balance de masa ---
    with h5py.File(dst, "r") as f:
        sum_after, n_neg = verify(f[mass_path], args.chunk, args.threshold)
    dm = (sum_after - st["sum_before"]) / st["sum_before"] * 100
    print(f"        verificacion: masas <= {args.threshold:g} restantes = {n_neg}")
    print(f"        masa total bariones: {st['sum_before']:.6e} -> {sum_after:.6e} "
          f"(Delta = {dm:+.4f}%)")
    print(f"\nOK -> {dst}")


if __name__ == "__main__":
    main()
