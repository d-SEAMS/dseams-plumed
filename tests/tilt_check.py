#!/usr/bin/env python3
"""Run plumed driver with DSEAMS_CAGES over two crystals in an orthorhombic
cell and in three tilted cells, and check the counts.

  tilt_check.py PLUMED_BIN MODULE_SO

Every tilt is a whole number of lattice constants, so each cell repeats the
same infinite crystal and every component must have the same value. The first
crystal is cubic diamond (ice Ic). The second is a simple-cubic lattice whose
unit cubes are 4:6 cages, with one guest in 64 of them.
"""
from __future__ import annotations

import math
import pathlib
import subprocess
import sys
import tempfile

BOND = 2.75
DIAMOND_REPS = 4
CUBE = 3.0
CUBE_REPS = 6
# xy, xz and yz in lattice constants
TILTS = [(0, 0, 0), (2, 0, 0), (0, 1, -1), (-1, 2, 1)]


def cubic_diamond(reps):
    a = 4.0 * BOND / math.sqrt(3.0)
    fcc = [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)]
    basis = fcc + [(x + 0.25, y + 0.25, z + 0.25) for (x, y, z) in fcc]
    pos = [((i + x) * a, (j + y) * a, (k + z) * a)
           for i in range(reps) for j in range(reps) for k in range(reps)
           for (x, y, z) in basis]
    return pos, a


def simple_cubic(reps):
    return [(i * CUBE, j * CUBE, k * CUBE)
            for i in range(reps) for j in range(reps) for k in range(reps)]


def check(plumed, module, atoms, reps, a, keywords, want):
    """One frame for each tilt; returns the number of cells that differ."""
    box = reps * a
    with tempfile.TemporaryDirectory(prefix="dseams-tilt-") as tmp:
        work = pathlib.Path(tmp)
        with open(work / "frame.xyz", "w") as fh:
            for xy, xz, yz in TILTS:
                fh.write(f"{len(atoms)}\n{box:.10f} 0 0 {xy * a:.10f} {box:.10f} 0 "
                         f"{xz * a:.10f} {yz * a:.10f} {box:.10f}\n")
                for element, (x, y, z) in atoms:
                    fh.write(f"{element} {x:.10f} {y:.10f} {z:.10f}\n")
        (work / "plumed.dat").write_text(
            "UNITS LENGTH=A\n"
            f"LOAD FILE={module}\n"
            f"c: DSEAMS_CAGES {keywords} CUTOFF=3.5 LENGTH_SCALE=1.0\n"
            f"PRINT ARG={','.join('c.' + name for name in want)} STRIDE=1 FILE=COUNTS FMT=%8.0f\n"
        )
        driver = subprocess.run(
            [plumed, "driver", "--plumed", "plumed.dat", "--ixyz", "frame.xyz",
             "--length-units", "A"],
            cwd=work, capture_output=True, text=True,
        )
        if driver.returncode != 0:
            sys.stderr.write(driver.stdout[-3000:])
            sys.stderr.write(driver.stderr[-3000:])
            raise SystemExit(f"plumed driver exited with {driver.returncode}")
        rows = [
            [int(float(x)) for x in line.split()[1:]]
            for line in (work / "COUNTS").read_text().splitlines()
            if line.strip() and not line.startswith("#")
        ]
    if len(rows) != len(TILTS):
        raise SystemExit(f"{len(rows)} rows for {len(TILTS)} cells")
    print(f"expected {want}")
    failed = 0
    for tilt, row in zip(TILTS, rows):
        got = dict(zip(want, row))
        wrong = {name: got[name] for name in want if got[name] != want[name]}
        print(f"  xy xz yz = {tilt} lattice constants: {'ok' if not wrong else wrong}")
        failed += bool(wrong)
    return failed


def main():
    plumed, module = sys.argv[1], sys.argv[2]
    pos, a = cubic_diamond(DIAMOND_REPS)
    n = len(pos)
    # A diamond lattice has two six-rings per site.
    failed = check(
        plumed, module, [("O", p) for p in pos], DIAMOND_REPS, a,
        f"ATOMS=1-{n} CANDIDATE=5.5 K=4",
        {"nice": n, "nmax": n, "nclus": 1, "nic": n, "nih": 0, "nmixed": 0,
         "chillice": n, "chillmax": n, "chillinterfacial": 0,
         "sixrings": 2 * n, "nclasses": 1},
    )
    sites = simple_cubic(CUBE_REPS)
    guests = [tuple(x + CUBE / 2 for x in p) for p in simple_cubic(4)]
    n = len(sites)
    failed += check(
        plumed, module, [("O", p) for p in sites] + [("C", p) for p in guests],
        CUBE_REPS, CUBE,
        f"ATOMS=1-{n} GUESTS={n + 1}-{n + len(guests)} CANDIDATE=4.5 K=6 "
        "SIGNATURE=4:6 GUEST_RADIUS=1.0",
        {"ncages": n, "noccupied": len(guests), "nmultiple": 0, "nfreeguest": 0},
    )
    if failed:
        raise SystemExit(f"{failed} cells have other counts")


if __name__ == "__main__":
    main()
