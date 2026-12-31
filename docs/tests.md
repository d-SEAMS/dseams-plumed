# Driver tests

Meson registers five `plumed driver` checks that exercise every mode of
`DSEAMS_CAGES`, and `feature_query`. When this build uses the seams-core
wrap and both readers are compiled in, Meson also registers
`reader_fail_pdb`, `reader_fail_gro`, `reader_fail_dcd`, and
`reader_fail_con`. Each runs `seams read` on a nonexistent path, an empty
file, and a mode-000 file, and requires exit 2 with a stderr line
`cannot read <path>`. Run the checks Meson registered:

```bash
pixi run test
```

For a non-pixi build, run Meson directly:

```bash
meson test -C build --print-errorlogs
```

## Registered checks

### Nucleation (`driver_nucleation`)

`tests/driver_check.py` converts a LAMMPS dump trajectory into an xyz file
with per-frame periodic cell vectors on the comment line, loads
`libdseams_plumed.so`, and runs `plumed driver` without requiring the
molfile plugin.

With no trajectory arguments, the script tests 4096 mW molecules of cubic
ice and verifies that every molecule belongs to a single cage cluster
(`nice == nmax == 4096`). It takes `mW_cubic.lammpstrj` when that file is
present, and otherwise `cubic-real-7.fixture.lammpstrj` from the source tree
of the engine:

```bash
pixi run python tests/driver_check.py \
  "$(pixi run which plumed)" "$PWD/build/libdseams_plumed.so"
```

Validate against your own LAMMPS dump and a `walk_compare`
reference table from `seams-core` to check `nice`, `nmax`, `chillice`, and
`chillmax` frame by frame:

```bash
pixi run python tests/driver_check.py \
  "$(pixi run which plumed)" "$PWD/build/libdseams_plumed.so" \
  trajectory.lammpstrj walk_compare.txt
```

### Ions (`driver_ions`)

`tests/ion_check.py` builds a 512-site cubic-diamond oxygen lattice with two
sites replaced by substitutional ions (510 oxygens, 2 ions) and checks
`nionice = 2`, `nionfront = 0`, `nionliq = 0`, while the remaining oxygen
lattice retains its cage assignment.

### Guests (`driver_guests`)

`tests/guest_check.py` builds a periodic `5x5x5` simple-cubic lattice (125
sites) with `K=6`, `SIGNATURE=4:6`, and 64 guests at unit-cube centres, and
checks `ncages = 125`, `noccupied = 64`, `nmultiple = 0`, and
`nfreeguest = 0`.

### Tilted cells (`driver_tilted`)

`tests/tilt_check.py` writes one 512-site cubic-diamond crystal in an
orthorhombic cell and in three tilted cells. The tilts are whole lattice
constants, so every cell repeats the same crystal. The script checks that
each cell gives the same cage, `CHILL+`, six-ring, and topology-class
counts, for example `nice = nmax = chillice = 512` and `sixrings = 1024`. A
`6x6x6` simple-cubic lattice with 64 guests goes through the same four cells
and must give `ncages = 216`, `noccupied = 64`, `nmultiple = 0`, and
`nfreeguest = 0`.

### Library (`driver_library`)

`tests/library_check.py` writes a cubic-diamond lattice, emits 3-hop and
2-hop libraries with `seams fingerprint --emit-library`, runs `plumed driver`
with `LIBRARY=ic.keys,ic2.keys`, and checks `nclasses = 1` and
`nnamed = 512`. Meson locates `seams` on `PATH` or uses the CLI built by the
`seams-core` wrap.

### Feature query (`feature_query`)

`DSEAMS_CAGES` never opens a structure file (frames come from the MD
engine). `tests/feature_check.py` checks the two `extern "C"`
functions the built `libdseams_plumed.so` exports, reporting whether the
linked `seams-core` engine was built with its optional
[chemfiles](https://chemfiles.org) (Protein Data Bank (PDB), GROMACS coordinate (GRO), and CHARMM or Nanoscale Molecular Dynamics (NAMD) trajectory (DCD)) and
[readcon-core](https://github.com/lode-org/readcon-core) (`.con`) readers:

```bash
pixi run python tests/feature_check.py \
  "$(pixi run which plumed)" "$PWD/build/libdseams_plumed.so"
```

This script queries those chemfiles and readcon readers on the linked engine.
It preloads the PLUMED kernel with `RTLD_GLOBAL` before loading the module
(matching the resolution `LOAD` gets inside a running `plumed driver`), then
calls `dseams_plumed_has_chemfiles()` and `dseams_plumed_has_readcon()`
through `ctypes`. Passing `--require-chemfiles` or `--require-readcon` makes
the check fail instead of skipping when a reader is absent. CI configures
`build-test` with `-Dseams-core:with_chemfiles=enabled -Dseams-core:with_readcon=enabled`
rather than auto-detection, so the script fails at once if a reader is missing.

### Missing and unreadable structure files (`reader_fail_pdb`, `reader_fail_gro`, `reader_fail_dcd`, `reader_fail_con`)

Registered only when this build uses the seams-core wrap and both readers
are compiled in. `tests/reader_fail_check.py` runs `seams read` on a
nonexistent file, an empty file, and a mode-000 file for one extension
(`pdb`, `gro`, `dcd`, or `con`). Each run must exit 2, write nothing to
stdout, and print a stderr line `cannot read <path>`. These checks exclusively
target missing or unreadable inputs rather than valid trajectories.

```bash
pixi run python tests/reader_fail_check.py \
  "$PWD/build/subprojects/seams-core/seams" pdb
```

## Running `plumed driver` on your own xyz trajectory

PLUMED's `--ixyz` reader accepts nine numbers on each frame's comment line
for the three lattice vectors (`ax ay az bx by bz cx cy cz`). This supports
per-frame isothermal-isobaric (NPT) box changes without `--box`. Pair
`--length-units A` with `UNITS LENGTH=A` and `LENGTH_SCALE=1.0` in `plumed.dat`:

```bash
plumed driver --plumed plumed.dat --ixyz traj.xyz --length-units A
```

To verify syntax and module loading without a trajectory:

```bash
plumed driver --natoms 4096 --parse-only --kt 2.49 --plumed plumed.dat
```
