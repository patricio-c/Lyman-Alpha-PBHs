#!/usr/bin/env python3
"""
snap2ic.py - compara un IC de SWIFT con un snapshot, y convierte el snapshot
             en un IC valido para reiniciar la simulacion.

Uso:
    python snap2ic.py --inspect IC.hdf5 SNAP.hdf5
    python snap2ic.py --convert SNAP.hdf5 IC_OUT.hdf5

Notas importantes:
  * En los SNAPSHOTS de SWIFT, /Header/Time es el tiempo interno del codigo,
    NO el factor de escala. El factor de escala esta en /Header/Scale-factor.
  * En los IC, la convencion es al reves: /Header/Time ES el factor de escala.
    Por eso get_a() distingue los dos casos y convert() escribe Time = a.
  * Los nombres de datasets cambian entre snapshot (plural) e IC (singular):
        InternalEnergies -> InternalEnergy
        SmoothingLengths -> SmoothingLength
  * Los campos derivados (Densities, Pressures, Temperatures, Potentials,
    Entropies, Softenings, etc.) NO van al IC: SWIFT los recalcula.
  * Los grupos /Cells, /Policy, /HydroScheme, /Parameters tampoco van:
    los offsets de /Cells quedarian inconsistentes.
"""

import sys
import argparse

import h5py
import numpy as np

# nombre en el snapshot -> nombre que espera el lector de IC
RENAME = {
    "InternalEnergies": "InternalEnergy",
    "SmoothingLengths": "SmoothingLength",
}

# lo minimo e imprescindible que necesita cada tipo de particula
KEEP = {
    "PartType0": ["Coordinates", "Velocities", "Masses", "ParticleIDs",
                  "InternalEnergies", "SmoothingLengths"],
    "PartType1": ["Coordinates", "Velocities", "Masses", "ParticleIDs"],
}

# se leen y escriben de a bloques para no volar la RAM del nodo
CHUNK = 10_000_000

# campos donde un valor <= 0 es un error fisico, no un detalle
POSITIVE_DEFINITE = ("Masses", "InternalEnergies")


def get_a(f):
    """Factor de escala. Snapshots: Scale-factor. ICs: Time."""
    attrs = f["Header"].attrs
    if "Scale-factor" in attrs:
        return float(np.atleast_1d(attrs["Scale-factor"])[0])
    return float(np.atleast_1d(attrs["Time"])[0])


def structure(path):
    """Devuelve {parts, header, units, a} de un archivo HDF5 de SWIFT."""
    out = {"parts": {}, "header": {}, "units": {}, "a": None}
    with h5py.File(path, "r") as f:
        for pt in [k for k in f if k.startswith("PartType")]:
            out["parts"][pt] = {n: f[pt][n].shape for n in f[pt]}
        if "Header" in f:
            out["header"] = dict(f["Header"].attrs)
            out["a"] = get_a(f)
        if "Units" in f:
            out["units"] = dict(f["Units"].attrs)
    return out


def inspect(ic_path, snap_path):
    ic = structure(ic_path)
    sn = structure(snap_path)

    print("=" * 72)
    print("DATASETS   (que se copia, que se renombra, que se descarta)")
    print("=" * 72)
    for pt in sorted(set(ic["parts"]) | set(sn["parts"])):
        keep = KEEP.get(pt)
        if keep is None:
            n = sn["parts"].get(pt, {}).get("Coordinates", (0,))[0]
            print(f"\n[{pt}]  ({n:,} particulas)  -- tipo no soportado, se omite entero")
            continue

        print(f"\n[{pt}]")
        sn_d = sn["parts"].get(pt, {})
        ic_d = ic["parts"].get(pt, {})

        for name in keep:
            if name in sn_d:
                dst = RENAME.get(name, name)
                tag = "copia" if dst == name else f"copia y renombra -> {dst}"
                mark = "" if dst in ic_d or not ic_d else "   (no estaba en el IC viejo)"
                print(f"  {name:38s} {tag}{mark}")
            else:
                print(f"  {name:38s} !! FALTA EN EL SNAPSHOT")

        descartados = sorted(set(sn_d) - set(keep))
        if descartados:
            print(f"  -- se descartan {len(descartados)}: {', '.join(descartados)}")

    print("\n" + "=" * 72)
    print("CONTEOS")
    print("=" * 72)
    for pt in sorted(set(ic["parts"]) | set(sn["parts"])):
        n_ic = ic["parts"].get(pt, {}).get("Coordinates", (0,))[0]
        n_sn = sn["parts"].get(pt, {}).get("Coordinates", (0,))[0]
        print(f"  {pt}: IC={n_ic:>13,}   snap={n_sn:>13,}   delta={n_sn - n_ic:>+13,}")
    print("  (un delta de gas negativo compensado por DM positivo = conversion gas->DM)")

    print("\n" + "=" * 72)
    print("UNITS   (tienen que ser identicas)")
    print("=" * 72)
    todo_ok = True
    for k in sorted(set(ic["units"]) | set(sn["units"])):
        a, b = ic["units"].get(k), sn["units"].get(k)
        if a is None or b is None:
            same = False
        else:
            same = np.allclose(np.atleast_1d(a).astype(float),
                               np.atleast_1d(b).astype(float))
        todo_ok &= same
        va = np.atleast_1d(a)[0] if a is not None else None
        vb = np.atleast_1d(b)[0] if b is not None else None
        print(f"  {k:36s} IC={va}  snap={vb}   {'ok' if same else '<-- DIFIERE'}")
    if not todo_ok:
        print("\n  !! Hay unidades distintas. NO convertir hasta entender por que.")

    print("\n" + "=" * 72)
    print("HEADER / COSMOLOGIA")
    print("=" * 72)
    for k in ("BoxSize", "Time", "Scale-factor", "Redshift", "NumPart_Total"):
        print(f"  {k:16s} IC={ic['header'].get(k)}")
        print(f"  {'':16s} snap={sn['header'].get(k)}")

    a = sn["a"]
    box = float(np.atleast_1d(sn["header"]["BoxSize"])[0])
    print()
    print(f"  ---> a_begin para el yml : {a:.8f}     (z = {1.0 / a - 1.0:.4f})")
    print(f"  ---> BoxSize interno     : {box:.6f}")
    print()
    print("  Unidades de longitud del yml (LOS, softening, etc):")
    print(f"    el box va de 0 a {box:.4f} en unidades internas (Mpc, sin h).")
    for lbh in (20.0, 40.0, 80.0):
        if abs(box * (lbh / box) - lbh) < 1e-9:
            pass
    print(f"    si pensabas el box como L Mpc/h, entonces h = L / {box:.4f}")
    print("    y CUALQUIER longitud en Mpc/h hay que dividirla por h para el yml.")


def check_ids(f):
    """Verifica unicidad global de ParticleIDs (critico si hubo splitting)."""
    print("  verificando unicidad de ParticleIDs...")
    ids = np.concatenate([f[pt]["ParticleIDs"][:] for pt in KEEP if pt in f])
    n = ids.size
    u = np.unique(ids).size
    ok = (n == u)
    print(f"  IDs: total={n:,}  unicos={u:,}   {'ok' if ok else '<-- DUPLICADOS'}")
    del ids
    return ok


def convert(snap_path, out_path, skip_id_check=False):
    with h5py.File(snap_path, "r") as s, h5py.File(out_path, "w") as o:
        a = get_a(s)
        print(f"snapshot : {snap_path}")
        print(f"           a = {a:.8f}   z = {1.0 / a - 1.0:.4f}")

        if skip_id_check:
            print("  (chequeo de IDs salteado por pedido explicito)")
        elif not check_ids(s):
            sys.exit("ERROR: hay ParticleIDs duplicados. Frenar y reasignar "
                     "antes de escribir el IC.")

        # unidades: se copian tal cual, sin tocar nada
        s.copy("Units", o)

        npart = np.zeros(7, dtype=np.int64)
        for pt in KEEP:
            if pt in s:
                npart[int(pt[-1])] = s[pt]["Coordinates"].shape[0]
        print(f"  NumPart_Total: {npart.tolist()}")

        h = o.create_group("Header")
        h.attrs["BoxSize"] = s["Header"].attrs["BoxSize"]
        h.attrs["Time"] = a                      # en un IC, Time ES el factor de escala
        h.attrs["NumPart_Total"] = npart.astype(np.uint32)
        h.attrs["NumPart_ThisFile"] = npart
        h.attrs["NumPart_Total_HighWord"] = np.zeros(7, dtype=np.uint32)
        h.attrs["MassTable"] = np.zeros(7, dtype=np.float64)  # masas por particula
        h.attrs["NumFilesPerSnapshot"] = 1
        h.attrs["Flag_Entropy_ICs"] = 0
        h.attrs["Dimension"] = 3

        for pt, keep in KEEP.items():
            if pt not in s:
                continue
            g = o.create_group(pt)
            n = npart[int(pt[-1])]
            for name in keep:
                if name not in s[pt]:
                    print(f"  FALTA {pt}/{name} -- se omite")
                    continue

                src = s[pt][name]
                dst_name = RENAME.get(name, name)
                dst = g.create_dataset(dst_name, shape=src.shape, dtype=src.dtype)

                bad = 0
                for i in range(0, n, CHUNK):
                    blk = src[i:i + CHUNK]
                    if name in POSITIVE_DEFINITE:
                        bad += int((blk <= 0).sum())
                    if np.issubdtype(blk.dtype, np.floating) and not np.isfinite(blk).all():
                        sys.exit(f"ERROR: NaN/inf en {pt}/{name}")
                    dst[i:i + CHUNK] = blk

                if bad:
                    sys.exit(f"ERROR: {pt}/{name} tiene {bad:,} valores <= 0")

                arrow = "" if dst_name == name else f" -> {dst_name}"
                print(f"  {pt}/{name}{arrow}   {tuple(src.shape)}  {src.dtype}")

    print()
    print(f"IC escrito: {out_path}")
    print()
    print("Para el yml:")
    print("  Cosmology:")
    print(f"    a_begin: {a:.8f}")
    print("  InitialConditions:")
    print(f"    file_name: {out_path}")
    print("    cleanup_h_factors: 0")
    print("    cleanup_velocity_factors: 0")


def main():
    p = argparse.ArgumentParser(
        description="Compara IC vs snapshot de SWIFT y convierte snapshot -> IC.")
    p.add_argument("--inspect", nargs=2, metavar=("IC", "SNAP"),
                   help="compara estructura, conteos, unidades y cosmologia")
    p.add_argument("--convert", nargs=2, metavar=("SNAP", "OUT"),
                   help="escribe un IC nuevo a partir del snapshot")
    p.add_argument("--skip-id-check", action="store_true",
                   help="saltea la verificacion de IDs unicos (usar con cuidado)")
    args = p.parse_args()

    if args.inspect:
        inspect(*args.inspect)
    elif args.convert:
        convert(*args.convert, skip_id_check=args.skip_id_check)
    else:
        p.print_help()


if __name__ == "__main__":
    main()
