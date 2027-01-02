# Changelog

All notable changes to this project are documented in this file.

The format is [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Unreleased notes live in [`changelog.d/`](changelog.d/) and are assembled
by [towncrier](https://towncrier.readthedocs.io/).

<!-- towncrier release notes start -->

## [0.6.1] - 2027-01-02

### Changed

- The Meson wrap builds seams-core `v2.21.1`. Beside a simulation that keeps every CPU busy, its neighbour lists no longer wait for threads without a CPU.


## [0.6.0] - 2027-01-01

### Changed

- The `seams-core` wrap moves to `v2.21.0` with `rgsafemath` 0.28.1.
  The `DSEAMS_CAGES` action uses `rgsafemath` Blue norms and exact superaccumulators for
  ion-shell distances, guest distances, and cage centroids when built against
  `seams-core` with `rgsafemath`.


## [0.5.6] - 2026-12-23

### Changed

- Pin `subprojects/seams-core.wrap`, `tests/check_engine_pin.py`, and CI `SEAMS_CORE_TAG` to `v2.20.0` (`rgsafemath` v0.9.0, `linkcell` v0.8.7). A pair within rounding of `CUTOFF` is decided exactly from the scaled coordinates and the box. `rgsafemath` is a required part of the engine, so `-Dseams-core:with_rgsafemath=disabled` stops the setup.

### Fixed

- `DSEAMS_CAGES` uses the right cell when the periodic box is tilted. It passed the box edges where the engine expects the bound spans of a LAMMPS dump, so the engine worked on a smaller cell, and the neighbour graphs, rings, cages and `CHILL+` labels of tilted boxes were wrong in every earlier release. Orthorhombic boxes are unaffected. The PLUMED-NEST source has the same correction, and `tests/tilt_check.py` compares one crystal in an orthorhombic cell and in three tilted cells.
- `README.org` and `docs/install.md` named `v2.14.0` as the engine the Meson wrap builds. They refer to `subprojects/seams-core.wrap` instead, which holds the tag.
- `tests/driver_check.py` finds the engine's cubic ice trajectory from every build directory. It searched relative to the working directory, so `driver_nucleation` failed when the build directory was outside the source tree.


## [0.5.5] - 2026-12-19

### Changed

- Pin `subprojects/seams-core.wrap`, `tests/check_engine_pin.py`, and CI `SEAMS_CORE_TAG` to `v2.18.8` (`rgsafemath` v0.8.0, `linkcell` v0.8.7) and refresh the deterministic PLUMED-NEST archive MD5 in `nest/nest.yml` for `v0.5.5`.


## [0.5.4] - 2026-12-19


### Fixed

- Harden `DseamsCages` input, atom-overlap, reduced-cell, and positive-box validation in both `src/DseamsCages.cpp` and the generated `nest/dseams_plumed.cpp`, and refresh the deterministic PLUMED-NEST archive MD5 in `nest/nest.yml`.
- Track `pixi.lock` in git so `locked: true` CI and release workflows stay reproducible, and update the pinned `micromamba` 2.10.0-0 SHA-256 in `.github/actions/test-env/action.yml`.


## [0.5.3] - 2026-12-19


### Added

- Verify exact `ICE` output parity in `tests/driver_check.py` between the default path and a fresh `plumed driver` subprocess with `SEAMS_PRODUCT=ozaki-ii` and `SEAMS_SUM=repro`.

### Changed

- Pin `subprojects/seams-core.wrap`, `tests/check_engine_pin.py`, and CI `SEAMS_CORE_TAG` to `v2.18.7` (pinning `rgsafemath` v0.7.0 and fixing cross-architecture double-double ring counts) and refresh the deterministic PLUMED-NEST archive MD5 in `nest/nest.yml` for `v0.5.3`.


## [0.5.2] - 2026-12-17


### Changed

- Pin `subprojects/seams-core.wrap` and CI `SEAMS_CORE_TAG` to `v2.18.5` and refresh the deterministic PLUMED-NEST archive MD5 in `nest/nest.yml` for `v0.5.2`.

### Fixed

- Fell back to `seams-core`'s `cubic-real-7.fixture.lammpstrj` fixture in `tests/driver_check.py` when no local override is supplied.


## [0.5.1] - 2026-12-17


### Fixed

- Pinned `subprojects/seams-core.wrap` to `v2.18.4`, separated `NEST_SEAMS_CORE_TAG` (`v2.14.0`) from the engine wrap pin in CI and Release workflows, and refreshed the deterministic PLUMED-NEST archive MD5 in `nest/nest.yml`.


## [0.5.0] - 2026-12-17


### Added

- Documentation site at https://plumed.dseams.info/ with install steps and a keyword reference.
- `libdseams_plumed.so` exports `dseams_plumed_has_chemfiles()` and
  `dseams_plumed_has_readcon()`. `tests/feature_check.py` checks those two
  flags. When the seams-core wrap is built with both readers,
  `tests/reader_fail_check.py` runs `seams read` on a nonexistent file, an
  empty file, and a mode-000 file for each of PDB, GRO, DCD, and `.con`,
  and requires exit 2, empty stdout, and a stderr line `cannot read <path>`.
  `DSEAMS_CAGES` does not read those files.

### Changed

- Pin `seams-core` v2.18.2 (optional `rgsafemath` v0.5.3 compensated/Ozaki-II/reproducible backend, `linkcell` v0.8.6, and upstream structure-reader guards) and harmonize TurtleTech repository standards.


## [0.4.1] - 2026-11-17

### Fixed

- The PLUMED-NEST archive now contains everything needed to run. Its source compiles with `plumed mklib` under gcc and libstdc++ and under clang and libc++. It keeps the upstream identifiers as they are. The archive bundles only the Eigen headers the source includes, together with the licences they require. It needs PLUMED 2.10 or later.


## [0.4.0] - 2026-11-17

### Added

- SIGNATURE accepts the named tables seams-core added after the v2.9.2
  engine in v0.3.1: 51264, 51268, sh, and sH, beside sodalite, alpha,
  512, 51262, hc, and ddc.

### Changed

- Engine wrap pins the seams-core tag v2.14.0. v0.3.1 wrapped engine
  v2.9.2. The tag includes the unreleased pins since then: v2.10.0 (F4,
  Zeron, TUM offload, and the water-type mask), ice XXI fingerprints,
  the audit fixes for undefined behavior and the IRA residual, the j815
  leftover batch, CHILL+ device-safe target loops, and the RDF
  minimum-image correction. The module reads the library field colored.

### Fixed

- CHILL+ counts follow the seams-core correction on a cutoff list. The
  old count used bonds after the neighbour row had already been cut to
  four. A crystal row needs four neighbours inside the cutoff.
- LOAD examples pass `./libdseams_plumed.so`. The dynamic loader does
  not search the working directory for a bare filename.


## [0.3.0] - 2026-09-02

### Added

- SIGNATURE counts closed polyhedra by ring-size census on the same
  frame as the seeded ice score.
- GUESTS and GUEST_RADIUS place guest atoms at the periodic centroid
  of each SIGNATURE cage and report noccupied, nmultiple, and
  nfreeguest.
- LIBRARY accepts several key libraries at different hop counts; the
  deepest library that knows an atom names it.
- A PLUMED-NEST egg under nest/ with ice, brine, and hydrate inputs.
- Continuous integration builds the module and runs the driver tests
  on every push.

## [0.2.1] - 2026-09-02

### Changed

- Engine wrap pinned to the seams-core revision that ships with this
  cut.

## [0.2.0] - 2026-09-02

### Added

- HOPS (default 3) and LIBRARY on DSEAMS_CAGES.
- Components nclasses (distinct local keys on the mutual graph) and
  nnamed (molecules the library names).
- Driver test library_check.py: a cubic lattice, a library from
  seams fingerprint --emit-library, nnamed and nclasses on the
  driver.

### Changed

- Engine wrap follows seams-core with readcon-core v0.14.10.
- README.org documents install against an installed PLUMED, LOAD,
  fix plumed before fix npt, every keyword and component, the
  three driver tests, and the citation.

## [0.1.0] - 2026-09-02

### Added

- DSEAMS_CAGES, a PLUMED Colvar with no derivatives: cage occupancy
  (nice), largest connected cluster (nmax), cluster count (nclus),
  ice Ic / Ih / mixed (nic, nih, nmixed), CHILL+ (chillice, chillmax,
  chillinterfacial), and six-rings (sixrings).
- Keywords ATOMS, CUTOFF, CANDIDATE, K, LENGTH_SCALE, COMPLETE.
- IONS and ION_CUTOFF, with components nionice, nionfront, nionliq.
- Driver tests against walk_compare on the mW cubic fixture and the
  figshare nucleation deposit; ion lattice sites as ice.

### Fixed

- Component names omit underscores, which PLUMED reserves.
- Meson reads the PLUMED include directory from the last line of
  `plumed info --include-dir`.
