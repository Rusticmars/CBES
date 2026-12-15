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
`tycalc 3` reads Materials Project JSON data, and `tycalc 4` reads ABINIT
netCDF data. Consult the input examples and source comments for their options
and data requirements; some legacy paths still need validation.

## Citing

Please include an appropriate citation for CBES and for any underlying
first-principles data or methods used in your work. The project still needs a
complete citation entry.
