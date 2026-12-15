"""Read electronic ABINIT netCDF data without AbiPy."""

from dataclasses import dataclass
import os
from pathlib import Path
from typing import Optional

import numpy as np


def crossing_branch_fit(bands, index):
    """Compare one-sided quadratic continuations in eV per grid step.

    Returns (status, same_cost, swap_cost, fit_error). Status 0 means the
    axis is too short, 1 means ambiguous, 2 prefers unchanged band indices,
    and 3 prefers exchanged indices. Costs are RMS energy-and-slope mismatch
    in eV, with slope measured over one grid step.
    """
    bands = np.asarray(bands, dtype=float)
    if bands.ndim != 2 or bands.shape[1] != 2:
        raise ValueError('Expected a k-point line with two bands.')
    if not 0 <= index < len(bands) or not np.isfinite(bands).all():
        raise ValueError('Invalid band line or crossing index.')
    if len(bands) < 9:
        return 0, np.nan, np.nan, np.nan

    offsets = np.array([-4, -3, -2, -1, 1, 2, 3, 4])
    samples = bands[(index + offsets) % len(bands)]
    fits = []
    residuals = []
    for x, y in ((offsets[:4], samples[:4]), (offsets[4:], samples[4:])):
        design = np.column_stack((np.ones(4), x, x * x))
        coeff, _, _, _ = np.linalg.lstsq(design, y, rcond=None)
        fits.append(coeff)
        residuals.append(y - design @ coeff)
    left, right = fits
    same = np.sqrt(np.mean((left[:2] - right[:2]) ** 2))
    swapped = np.sqrt(np.mean((left[:2] - right[:2, ::-1]) ** 2))
    error = np.sqrt(np.mean(np.concatenate(residuals, axis=0) ** 2))
    difference = abs(same - swapped)
    if difference <= max(0.2 * max(same, swapped), 3 * error, 1e-10):
        status = 1
    else:
        status = 2 if same < swapped else 3
    return status, same, swapped, error


@dataclass(frozen=True)
class AbinitElectronData:
    """Electronic data in ABINIT units; absent file metadata is None."""

    eigenvalues_ha: np.ndarray
    kpoints_reduced: np.ndarray
    band_counts: np.ma.MaskedArray
    fermi_energy_ha: float
    occupations: Optional[np.ndarray] = None
    kpoint_weights: Optional[np.ndarray] = None
    primitive_vectors_bohr: Optional[np.ndarray] = None
    atomic_numbers: Optional[np.ndarray] = None
    atom_species: Optional[np.ndarray] = None
    reduced_atom_positions: Optional[np.ndarray] = None
    spinor_components: Optional[int] = None


def read_abinit_electrons(path):
    """Read an ABINIT GSR.nc or EIG.nc file, preserving both spin channels.

    EIG files do not contain a crystal structure or k-point weights. They
    cannot alone supply all data required for a transport calculation. Missing
    band counts are masked rather than inferred from the array dimensions.
    """
    from netCDF4 import Dataset

    path = Path(path)
    # The Windows netCDF/HDF5 library may not open UNC paths directly.
    if os.name == 'nt' and str(path).startswith('\\\\'):
        source = Dataset('abinit.nc', memory=path.read_bytes())
    else:
        source = Dataset(str(path), 'r')
    with source as dataset:
        variables = dataset.variables
        if 'eigenvalues' in variables:
            names = ('eigenvalues', 'reduced_coordinates_of_kpoints',
                     'number_of_states', 'fermi_energy')
        elif 'Eigenvalues' in variables:
            names = ('Eigenvalues', 'Kptns', 'NBandK', 'fermie')
        else:
            raise ValueError(f'{path}: not a supported ABINIT GSR or EIG file')

        def read(name, required=True, allow_masked=False):
            if name not in variables:
                if required:
                    raise ValueError(f'{path}: missing required variable {name}')
                return None
            data = np.ma.asarray(variables[name][:])
            if np.ma.is_masked(data) and not allow_masked:
                raise ValueError(f'{path}: variable {name} contains missing values')
            return data if allow_masked else np.asarray(data)

        energies = read(names[0])
        kpoints = read(names[1])
        counts = read(names[2], allow_masked=True)
        fermi = read(names[3])
        if energies.ndim != 3 or energies.shape[0] not in (1, 2):
            raise ValueError(f'{path}: expected eigenvalues with shape (1 or 2, nkpt, nband)')
        nspin, nkpt, nband = energies.shape
        if nkpt == 0 or nband == 0 or kpoints.shape != (nkpt, 3):
            raise ValueError(f'{path}: invalid k-point or band dimensions')
        known_counts = counts.compressed()
        if (counts.shape != (nspin, nkpt) or not np.isfinite(known_counts).all()
                or not np.equal(known_counts, np.floor(known_counts)).all()
                or np.any(known_counts < 1) or np.any(known_counts > nband)):
            raise ValueError(f'{path}: invalid band counts')
        if (fermi.size != 1 or not np.isfinite(fermi).all()
                or not np.isfinite(kpoints).all()):
            raise ValueError(f'{path}: non-finite Fermi energy or k-points')
        for spin in range(nspin):
            for kpoint in range(nkpt):
                count = counts[spin, kpoint]
                if not np.ma.is_masked(count) and not np.isfinite(
                        energies[spin, kpoint, :int(count)]).all():
                    raise ValueError(f'{path}: non-finite eigenvalues')

        units = getattr(variables[names[0]], 'units', 'atomic units').lower()
        fermi_units = getattr(variables[names[3]], 'units', 'atomic units').lower()
        if units not in ('atomic units', 'hartree') or fermi_units not in ('atomic units', 'hartree'):
            raise ValueError(f'{path}: expected eigenvalues and Fermi energy in Hartree')

        occupations = read('occupations', required=False)
        weights = read('kpoint_weights', required=False)
        vectors = read('primitive_vectors', required=False)
        numbers = read('atomic_numbers', required=False)
        species = read('atom_species', required=False)
        positions = read('reduced_atom_positions', required=False)
        for name, value, shape in (
            ('occupations', occupations, energies.shape),
            ('kpoint_weights', weights, (nkpt,)),
            ('primitive_vectors', vectors, (3, 3)),
        ):
            if value is not None and (value.shape != shape or not np.isfinite(value).all()):
                raise ValueError(f'{path}: invalid {name}')
        if numbers is not None and (numbers.ndim != 1 or not np.isfinite(numbers).all()):
            raise ValueError(f'{path}: invalid atomic_numbers')
        if species is not None and (species.ndim != 1 or not np.isfinite(species).all()):
            raise ValueError(f'{path}: invalid atom_species')
        if positions is not None and (positions.ndim != 2 or positions.shape[1] != 3
                                      or not np.isfinite(positions).all()):
            raise ValueError(f'{path}: invalid reduced_atom_positions')
        if species is not None and positions is not None and len(species) != len(positions):
            raise ValueError(f'{path}: atom species and position counts differ')
        if species is not None and numbers is not None and (
                np.any(species < 1) or np.any(species > len(numbers))
                or not np.equal(species, np.floor(species)).all()):
            raise ValueError(f'{path}: atom_species contains an invalid index')

        return AbinitElectronData(
            energies, kpoints, counts.astype(int), float(fermi.item()),
            occupations, weights, vectors, numbers, species, positions,
            len(dataset.dimensions['number_of_spinor_components'])
            if 'number_of_spinor_components' in dataset.dimensions else None,
        )
