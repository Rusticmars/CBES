# CBES

CBES (Coupled Boltzmann Equation Solver) calculates electronic and phonon
transport coefficients using the Boltzmann equation in the relaxation-time
approximation. It can use model dispersions or supported first-principles data.
The [historical user manual](Docs/User_guide.pdf) describes the theory,
equations, and original implementation. It dates from 2017, so its installation
and input instructions may not reflect the current code.

The program is currently run from the source tree; package installation
metadata is still being modernized.

## Running from source

Install the Python dependencies required by the selected calculation mode.
From the `Input_files` directory, run:

```console
python ..\src\CBES.py tfiles
```

On Linux or macOS, use `python ../src/CBES.py tfiles`. The tfile's first line
names the material input file and its second line names the log file. Input
paths and generated output files are relative to the current working directory.
The output data files use the `out` filename prefix.

## Fermi-surface grid mode (tycalc 5)

This mode calculates zeroth-order electronic transport from a periodic,
Gamma-centered Fermi-surface eigenvalue grid saved as an `.npz` file. It
does not require phonon data or ABINIT/netCDF dependencies. Use a fixed
chemical potential, constant relaxation time, and no electron-phonon
correction. For example:

```text
tycalc 5
tykpt 1
tyeng 7
tyerlax 1 7
tycpl 0
chempottype 1
fixedchem 0.0
tstep 1
tmin 300
tmax 300
tempscale 1
kgrdsz 6 6 6
primlat general
tauconst 1.0e-14
elecden 1.0e19
fsgridloc path/to/fermi_surface.npz
```

Set `kgrdsz` to the actual grid dimensions in the file. The `.npz` must
contain:

* `eigenvalues_ha`: energies in Hartree with shape
  `(1 or 2, Nx, Ny, Nz, nband)`. Two spin channels are combined as separate
  bands.
* `reciprocal_lattice_ang_inv`: reciprocal lattice vectors in 1/Angstrom,
  shape `(3, 3)`.
* `real_lattice_ang`: real lattice vectors in Angstrom, shape `(3, 3)`.

`fixedchem` is given in eV and `elecden` in cm<sup>-3</sup>; the latter is
used to calculate mobility.

Only the zeroth-order electronic conductivity, Seebeck coefficient, and
mobility outputs are meaningful in this mode. Phonon thermal conductivity and
phonon-drag outputs are not calculated from this data.

## Other calculation modes

The example input files in `Input_files` demonstrate model-based workflows.
`tycalc 1` and `tycalc 2` use the model temperature-sweep path; the
zeroth/first Onsager correction is selected separately with `tycpl`.
`tycalc 3` uses Materials Project data; that legacy path still needs validation.
`tycalc 4` reads a full ABINIT electronic grid as described below.

## Importing ABINIT electronic data

The standalone `abinit_io` reader imports ABINIT electronic `GSR.nc` and
`EIG.nc` files. Install the optional dependency with
`python -m pip install netCDF4`. From the repository root:

```python
from src.abinit_io import read_abinit_electrons

data = read_abinit_electrons("path/to/abinito_DS1_GSR.nc")
print(data.eigenvalues_ha.shape)  # (spin, k-point, band)
print(data.kpoints_reduced.shape)
```

Energies and the Fermi energy are in Hartree; primitive lattice vectors,
when present, are in Bohr. Spin channels remain separate. Band counts are a
masked array: a masked entry means the file did not supply a count and the
valid bands at that spin and k-point are unknown. EIG files do not contain
the structure or k-point weights needed for transport. On Windows, UNC paths
are loaded into memory in full because the netCDF/HDF5 library may not open
them directly.

### Electronic transport from an ABINIT grid (tycalc 4)

Use a `GSR.nc` file containing a **complete, uniform** Brillouin-zone grid
with equal normalized weights, a known uniform band count, and collinear
non-spinor data. Set `kgrdsz` to the input grid dimensions (at least three
points per direction). For example:

```text
tycalc 4
tykpt 1
tyeng 3
gsnetcdf path/to/abinito_DS1_GSR.nc
kgrdsz 6 6 6
tyerlax 1 7
tauconst 1.0e-14
chempottype 1
fixedchem 0.0
tycpl 0
tstep 1
tmin 300
tmax 300
tempscale 1
elecden 1.0e19
```

`fixedchem` is an absolute energy in eV, in the same energy reference as
the GSR eigenvalues; `elecden` is in cm<sup>-3</sup>. Both spin channels are
included when present. The calculation uses periodic central differences
on the input grid for velocities; it does not interpolate, so grid convergence
must be checked. For multiple bands, `out.crossing_candidates` lists adjacent
bands within 0.01 eV of one another and within the transport energy window.
It contains spin (1-based), grid indices (0-based), reduced k-point coordinates,
band indices (1-based), the energy gap in eV, and each band's Cartesian
finite-difference velocity in m/s. These are candidates, not proven crossings;
crossings between points may be missed. Energy-only finite differences can give
wrong velocities at crossings. A denser *source calculation* or independent
velocity data is needed to assess ambiguity; interpolation alone cannot recover
missing information.

`out.crossing_fits` reports an experimental branch-continuation preference for
each candidate and each grid axis. Four energy samples on each side are fit
independently to quadratics in grid-step displacement; the energy and slope
at the candidate are compared for unchanged and exchanged band indices. The
slopes are derived from the same energies, not independent velocity data.
Columns are `spin i j k band1 axis status same_cost_eV swap_cost_eV
fit_error_eV`, with axis 0, 1, 2 and zero-based grid indices. Spin and band
indices are 1-based. Status 0 means fewer than nine points along the axis;
1 means ambiguous; 2 and 3 indicate a preference for unchanged or exchanged
indices. The costs combine energy and slope mismatch over one grid step;
the ambiguity threshold is heuristic, not a statistical confidence interval.
The fits use periodic neighbors, and neither change transport velocities nor
establish whether a crossing is true or avoided. Nearby third bands, other
crossings in the fit window, or coarse sampling can invalidate a preference.

Irreducible meshes, band paths, spinor calculations, phonon inputs,
density-based chemical potentials, and first-order coupling are not
supported in this mode. Only zeroth-order electronic transport outputs are
meaningful. Phonon netCDF import has not been validated.

Mobility is calculated from the user-supplied positive `elecden`, not a density
derived from the bands. The existing six-component output files retain their
format; `.seeb.tensor`, `.seebzero.tensor`, `.pelt.tensor`, `.peltzero.tensor`
and `.phondrag.tensor` additionally contain all nine tensor components in row
order after the temperature.

## Citing

Please include an appropriate citation for CBES and for any underlying
first-principles data or methods used in your work. The project still needs a
complete citation entry.
