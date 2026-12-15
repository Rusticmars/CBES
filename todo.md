# CBES TODO

Prioritize validating the scientific data paths and the calculations that are
not yet covered by reproducible tests.

## P0 — Validate external-data workflows

- [ ] Run `tycalc=3` against representative Materials Project data; API access,
  parsing, and interpolation are not validated.
- [ ] Check `tycalc=4` grid convergence and validate against an external
  transport reference. A real complete ABINIT grid has been exercised and
  compared with an independent finite-difference conductivity sum, but the
  underlying finite-difference method remains grid-dependent.
- [ ] Develop and validate a crossing-aware velocity method. The experimental
  quadratic-fit diagnostic suggests branch continuations, but cannot prove
  connectivity, distinguish narrow avoided crossings, or detect all crossings
  between k-points; transport velocities remain unchanged.
- [ ] Develop and validate magnetic-symmetry reconstruction for irreducible
  ABINIT meshes and support for phonon data before enabling those paths.
- [ ] Document which legacy calculation paths are supported and reject
  incomplete combinations clearly.

## P1 — Expand numerical and input validation

- [ ] Test density-based chemical-potential convergence, including
  non-convergence and tolerance behavior.
- [ ] Add independent regression cases for phonon transport, first-order
  electron-phonon corrections, and non-cubic material tensors.
- [ ] Add explicit handling and tests for empty reduced grids, non-finite
  energies/velocities, singular Onsager matrices, and invalid input files.
- [ ] Verify relaxation-time file loading against representative data.

## P1 — Decide what legacy methods CBES supports

- [ ] Triage the known incomplete paths and either implement/test or reject and
  document them:
  - `tyeng=1` exits as broken.
  - Tight-binding support is commented out.
  - JSON/Materials Project loading is outdated or incomplete; JSON phonon
    loading is not implemented.
  - NetCDF phonon-grid search is marked unfinished.
- [ ] Document which scattering and transport options can be combined,
  especially modes without phonon data or phonon-drag corrections.

## P2 — Make the project installable and maintainable

- [ ] Replace the incomplete `setup.py` metadata with a modern package
  configuration and declare runtime dependencies, including optional
  dependencies for ABINIT/netCDF workflows.
- [ ] Define a supported Python version and test installation in a clean
  environment.
- [ ] Make module imports and package layout consistent, then expose a reliable
  command-line entry point.
- [ ] Add automated CI to install dependencies, run tests, and check syntax.
- [ ] Replace positional configuration lists (`vrs`, `commands`, and `filesin`)
  with named, validated structures, incrementally and without changing
  scientific behavior.
- [ ] Standardize logging, input errors, and resource cleanup (including
  multiprocessing pools and opened files).
- [ ] Expand the user guide with installation, input format, units, supported
  modes, limitations, and citation instructions.
- [ ] Remove obsolete commented-out code and stale TODOs after confirming they
  are not part of a supported workflow.
