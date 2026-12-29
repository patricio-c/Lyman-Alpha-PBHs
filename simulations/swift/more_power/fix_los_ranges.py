#!/usr/bin/env python
"""
fix_los_ranges.py - Corrige los rangos de LineOfSight en archivos .yml de SWIFT.

El bug: allowed_los_range_* y range_when_shooting_down_* se escribieron con el
tamano de caja en Mpc/h (40 u 80) cuando la unidad de longitud interna es Mpc.
Una caja de 40 Mpc/h son 40/h = 58.7372 Mpc internos, asi que SWIFT integraba
cada linea de visión solo hasta 40 de 58.7372 y descartaba el 31.9% final.

Es division por h, NO multiplicacion: 40*0.681 = 27.24 empeoraria el problema.

Este script NO hace esa cuenta a mano: lee BoxSize directamente del archivo de
condiciones iniciales que el .yml apunta, que es la fuente de verdad. Si no
puede leerlo, cae a BOX/h usando la h del propio .yml.

Uso:
    python fix_los_ranges.py NB_1/NB_1.yml              # muestra el cambio
    python fix_los_ranges.py NB_1/NB_1.yml --apply      # lo aplica
    python fix_los_ranges.py */*.yml --apply            # todas
    python fix_los_ranges.py make_ics.sh --apply        # el generador
"""

import argparse
import glob
import os
import re
import shutil
import sys

RANGE_KEYS = [
    "allowed_los_range_x", "allowed_los_range_y", "allowed_los_range_z",
    "range_when_shooting_down_x", "range_when_shooting_down_y",
    "range_when_shooting_down_z",
]


def box_from_ic(yml_text, yml_path):
    """BoxSize [unidades internas] leido del IC que apunta el yml."""
    m = re.search(r"^\s*file_name:\s*(\S+)", yml_text, re.M)
    if not m:
        return None, "el yml no declara file_name"
    ic = m.group(1)
    if not os.path.isabs(ic):
        ic = os.path.join(os.path.dirname(os.path.abspath(yml_path)), ic)
    if not os.path.exists(ic):
        return None, f"no existe el IC {ic}"
    try:
        import h5py
        import numpy as np
        with h5py.File(ic, "r") as f:
            b = np.atleast_1d(f["Header"].attrs["BoxSize"])
            return float(b[0]), f"BoxSize del IC ({os.path.basename(ic)})"
    except Exception as ex:
        return None, f"no pude leer el IC: {ex}"


def box_from_h(yml_text):
    """Respaldo: BOX/h con la h del propio yml y el valor actual del rango."""
    mh = re.search(r"^\s*h:\s*([0-9.eE+-]+)", yml_text, re.M)
    mr = re.search(r"^\s*allowed_los_range_x:\s*\[\s*0\s*,\s*([0-9.eE+-]+)\s*\]",
                   yml_text, re.M)
    if not (mh and mr):
        return None, "no encontre h o el rango actual"
    h = float(mh.group(1))
    box_h = float(mr.group(1))
    return box_h / h, f"BOX/h = {box_h:g}/{h:g}"


def fix_yml(path, apply_it):
    text = open(path).read()
    box, src = box_from_ic(text, path)
    if box is None:
        note = src
        box, src = box_from_h(text)
        if box is None:
            print(f"  {path}: NO PUEDO determinar la caja ({note}; {src})")
            return False
        src += f"  [respaldo: {note}]"

    new = text
    changed = []
    for k in RANGE_KEYS:
        pat = re.compile(rf"^(\s*{k}:\s*)\[\s*([0-9.eE+-]+)\s*,\s*([0-9.eE+-]+)\s*\]",
                         re.M)
        m = pat.search(new)
        if not m:
            continue
        cur = float(m.group(3))
        if abs(cur - box) < 1e-4 * box:
            continue
        new = pat.sub(lambda mm: f"{mm.group(1)}[0, {box:.4f}]", new, count=1)
        changed.append((k, cur, box))

    if not changed:
        print(f"  {path}: ya correcto (caja = {box:.4f}, via {src})")
        return True

    print(f"  {path}: caja = {box:.4f} internas, via {src}")
    for k, cur, nb in changed:
        pct = 100.0 * cur / nb
        print(f"      {k}: [0, {cur:g}] -> [0, {nb:.4f}]   "
              f"(integraba solo el {pct:.1f}% de la caja)")
    if apply_it:
        shutil.copy(path, path + ".bak")
        open(path, "w").write(new)
        print(f"      aplicado (respaldo en {os.path.basename(path)}.bak)")
    return True


def fix_generator(path, apply_it):
    """
    En make_ics.sh, reemplaza [0, ${BOX}.] por [0, ${BOXINT}] e inserta el
    calculo de BOXINT = BOX/HUBBLE justo despues de la definicion de BOX.
    """
    text = open(path).read()
    if "BOXINT" in text:
        print(f"  {path}: ya parcheado")
        return True
    if "${BOX}." not in text:
        print(f"  {path}: no encontre el patron [0, ${{BOX}}.]")
        return False

    mh = re.search(r"^\s*h:\s+([0-9.eE+-]+)", text, re.M)
    hval = mh.group(1) if mh else "0.681"

    new = re.sub(
        r"^(BOX=(\d+).*)$",
        lambda m: (
            m.group(1) + "\n"
            f"HUBBLE={hval}\n"
            "# La unidad de longitud interna es Mpc, pero BOX esta en Mpc/h.\n"
            "# Los rangos de LineOfSight van en unidades INTERNAS: BOX/h.\n"
            "BOXINT=$(awk -v b=$BOX -v h=$HUBBLE 'BEGIN{printf \"%.4f\", b/h}')"
        ),
        text, count=1, flags=re.M)
    new = new.replace("[0, ${BOX}.]", "[0, ${BOXINT}]")

    n = text.count("[0, ${BOX}.]")
    print(f"  {path}: {n} rangos -> [0, ${{BOXINT}}] con BOXINT = BOX/{hval}")
    if apply_it:
        shutil.copy(path, path + ".bak")
        open(path, "w").write(new)
        print(f"      aplicado (respaldo en {os.path.basename(path)}.bak)")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--apply", action="store_true",
                    help="escribir los cambios (por defecto solo muestra)")
    args = ap.parse_args()

    files = []
    for p in args.paths:
        files.extend(sorted(glob.glob(p)) or [p])

    print(f"\n{'APLICANDO' if args.apply else 'SIMULACION (usa --apply)'}\n")
    ok = True
    for p in files:
        if not os.path.exists(p):
            print(f"  {p}: no existe")
            ok = False
        elif p.endswith((".sh",)):
            ok &= fix_generator(p, args.apply)
        else:
            ok &= fix_yml(p, args.apply)
    print()
    if not args.apply:
        print("Nada se modifico. Volve a correr con --apply.")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
