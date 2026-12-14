# CBES TODO

This list prioritizes getting a clear, reproducible calculation working before
expanding or refactoring the code. Check items off only after they are
implemented and validated.

## P0 — Make the advertised calculation modes consistent

- [x] Route `tycalc 2` through the model-based temperature-sweep workflow used
  by `tycalc 1`, consistent with the example inputs. The first correction is
  controlled separately by `tycpl`.
- [ ] Reconcile and smoke-test all supported `tycalc` modes, and ensure
  unsupported values fail clearly. Mode routing is now unit-tested; full
  calculation smoke tests remain.
- [ ] Add a minimal end-to-end smoke test for each calculation mode that is
  intended to be supported. It should fail clearly for unsupported or
  inconsistent inputs rather than entering the wrong path.
- [ ] Update the example input files and run instructions to use a supported
  mode and describe its required inputs.

## P1 — Establish correctness with tests

- [x] Add a test suite. It currently covers `tycalc` mode routing; broader
  scientific and input-path coverage remains below.
- [ ] Cover input parsing and validation, grid generation/reduction,
  chemical-potential calculation, relaxation-time dispatch, and transport
  coefficient output with focused tests.
- [ ] Add numerical regression cases with known or independently calculated
  results, including anisotropic transport and multi-band/spin-polarized data.
- [ ] Verify and, if necessary, correct the logarithmic temperature-spacing
  formula in `src/transport_coeffs.py`.
- [ ] Exercise the `tycalc=5` Fermi-surface `.npz` workflow end to end using a
  small synthetic grid. Check units, periodic finite differences, spin handling,
  fixed chemical potential, and the documented limitation to constant
  relaxation time and zeroth-order electronic transport.
- [ ] Check numerical edge cases and report actionable errors: empty/reduced
  grids, non-finite values, singular Onsager matrices, and chemical-potential
  non-convergence.

## P1 — Decide what legacy modes CBES supports

- [ ] Triage the known incomplete paths and either make them work with tests or
  clearly reject/document them:
  - `tyeng=1` exits as broken.
  - Tight-binding support is commented out.
  - JSON/Materials Project loading is outdated or incomplete; JSON phonon
    loading is not implemented.
  - NetCDF phonon-grid search is marked unfinished.
  - Relaxation-time file loading is marked as needing testing.
- [ ] Verify supported ABINIT/netCDF electron and phonon readers against known
  input files and document their required dependencies and units.
- [ ] Document which scattering and transport options are supported together,
  especially modes that do not provide phonons or phonon-drag corrections.

## P2 — Make the project installable and runnable

- [ ] Replace the incomplete `setup.py` metadata with a modern package
  configuration and declare runtime dependencies, including optional
  dependencies for ABINIT/netCDF workflows.
- [ ] Fix the README reference in `setup.py` (`README.txt` is not present) and
  provide valid project metadata, version, and license information.
- [ ] Define a supported Python version and test installation in a clean
  environment.
- [ ] Make module imports and package layout consistent, then expose a reliable
  command-line entry point instead of relying on running copied source files.
- [ ] Add a small, reproducible example with expected outputs and dependencies.

## P2 — Improve maintainability and contributor workflow

- [ ] Add automated CI to install the supported dependencies, run tests, and
  check Python syntax.
- [ ] Replace positional configuration lists (`vrs`, `commands`, and
  `filesin`) with named, validated structures, incrementally and without
  changing scientific behavior.
- [ ] Standardize logging, input errors, and resource cleanup (including
  multiprocessing pools and opened files).
- [ ] Update the user guide and README with installation, input format, units,
  supported modes, limitations, and citation instructions.
- [ ] Remove obsolete commented-out code and stale TODOs after confirming they
  are not part of a supported workflow.
