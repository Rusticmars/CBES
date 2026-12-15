from pathlib import Path
import multiprocessing
import os
import runpy
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

import numpy as np
import scipy.constants as sc

try:
    from netCDF4 import Dataset
except ImportError:
    Dataset = None

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from abinit_io import read_abinit_electrons
import file_manager
import input_check


class ImmediateResult:
    def __init__(self, function, args):
        self.value = function(*args)

    def get(self):
        return self.value


class ImmediatePool:
    def __init__(self, processes):
        pass

    def apply_async(self, function, args):
        return ImmediateResult(function, args)

    def map(self, function, values):
        return [function(value) for value in values]

    def close(self):
        pass

    def join(self):
        pass


@unittest.skipIf(Dataset is None, 'netCDF4 is not installed')
class AbinitElectronImportTests(unittest.TestCase):
    def setUp(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tempdir.cleanup)
        self.path = Path(self.tempdir.name) / 'data.nc'

    def create_file(self, kind, missing_counts=False, units='Hartree'):
        with Dataset(str(self.path), 'w') as ds:
            for name, size in (('spin', 2), ('kpt', 2), ('band', 3), ('xyz', 3)):
                ds.createDimension(name, size)
            names = (('eigenvalues', 'reduced_coordinates_of_kpoints',
                      'number_of_states', 'fermi_energy')
                     if kind == 'gsr' else ('Eigenvalues', 'Kptns', 'NBandK', 'fermie'))
            energies = ds.createVariable(names[0], 'f8', ('spin', 'kpt', 'band'))
            energies.units = units
            energies[:] = np.arange(12).reshape(2, 2, 3) / 10
            ds.createVariable(names[1], 'f8', ('kpt', 'xyz'))[:] = [
                [0, 0, 0], [0.25, 0, 0]
            ]
            counts = ds.createVariable(names[2], 'i4', ('spin', 'kpt'))
            counts[0, :] = [3, 2]
            if not missing_counts:
                counts[1, :] = [3, 3]
            fermi = ds.createVariable(names[3], 'f8', ())
            fermi.units = 'Hartree'
            fermi.assignValue(0.5)
            if kind == 'gsr':
                ds.createVariable('occupations', 'f8', ('spin', 'kpt', 'band'))[:] = 1
                ds.createVariable('kpoint_weights', 'f8', ('kpt',))[:] = [0.5, 0.5]
                ds.createVariable('primitive_vectors', 'f8', ('xyz', 'xyz'))[:] = np.eye(3) * 5

    def test_gsr_preserves_spin_and_crystal_data(self):
        self.create_file('gsr')
        data = read_abinit_electrons(self.path)
        self.assertEqual(data.eigenvalues_ha.shape, (2, 2, 3))
        self.assertEqual(data.eigenvalues_ha[1, 0, 0], 0.6)
        np.testing.assert_array_equal(data.band_counts, [[3, 2], [3, 3]])
        np.testing.assert_allclose(data.primitive_vectors_bohr, np.eye(3) * 5)
        np.testing.assert_allclose(data.kpoint_weights, [0.5, 0.5])
        self.assertEqual(data.fermi_energy_ha, 0.5)

    def test_eig_preserves_missing_band_counts(self):
        self.create_file('eig', missing_counts=True)
        data = read_abinit_electrons(self.path)
        np.testing.assert_array_equal(np.ma.getmaskarray(data.band_counts),
                                      [[False, False], [True, True]])
        self.assertIsNone(data.primitive_vectors_bohr)
        self.assertIsNone(data.kpoint_weights)
        self.assertEqual(data.eigenvalues_ha[1, 0, 0], 0.6)

    def test_rejects_invalid_energy_units_and_band_counts(self):
        self.create_file('eig', units='eV')
        with self.assertRaisesRegex(ValueError, 'Hartree'):
            read_abinit_electrons(self.path)
        self.create_file('eig')
        with Dataset(str(self.path), 'a') as ds:
            ds.variables['NBandK'][0, 0] = 4
        with self.assertRaisesRegex(ValueError, 'band counts'):
            read_abinit_electrons(self.path)

    def test_rejects_unsupported_file(self):
        with Dataset(str(self.path), 'w'):
            pass
        with self.assertRaisesRegex(ValueError, 'not a supported'):
            read_abinit_electrons(self.path)

    def create_transport_grid(self, n=6, bands=1):
        axes = (np.arange(n) + 0.25) / n
        grid = np.stack(np.meshgrid(axes, axes, axes, indexing='ij'), axis=-1)
        kpoints = grid.reshape(-1, 3)
        energy = 0.002 * (np.cos(2*np.pi*kpoints[:, 0]) +
                          0.8*np.cos(2*np.pi*kpoints[:, 1]) +
                          0.6*np.cos(2*np.pi*kpoints[:, 2]))
        order = np.random.default_rng(42).permutation(n**3)
        with Dataset(str(self.path), 'w') as ds:
            for name, size in (('number_of_spinor_components', 1), ('spin', 2),
                               ('kpt', n**3), ('band', bands), ('xyz', 3)):
                ds.createDimension(name, size)
            eig = ds.createVariable('eigenvalues', 'f8', ('spin', 'kpt', 'band'))
            eig.units = 'atomic units'
            eig[0, :, 0] = energy[order]
            eig[1, :, 0] = energy[order] + 0.0002
            if bands == 2:
                eig[:, :, 1] = eig[:, :, 0] + 0.005 / 27.211386245988
            ds.createVariable('reduced_coordinates_of_kpoints', 'f8', ('kpt', 'xyz'))[:] = kpoints[order]
            ds.createVariable('number_of_states', 'i4', ('spin', 'kpt'))[:] = bands
            fermi = ds.createVariable('fermi_energy', 'f8', ())
            fermi.assignValue(0)
            ds.createVariable('kpoint_weights', 'f8', ('kpt',))[:] = 1 / n**3
            ds.createVariable('primitive_vectors', 'f8', ('xyz', 'xyz'))[:] = np.eye(3) * 8
        return grid, energy

    def test_complete_grid_runs_transport_and_preserves_spin(self):
        grid, energy = self.create_transport_grid()
        n = 6
        commands = [0] * 22
        commands[0], commands[2], commands[3] = 4, 3, [7]
        commands[7:10] = [n] * 3
        commands[20] = 1
        vrs = [0.0] * 61
        vrs[21] = 1e25
        vrs[59] = 2
        files = [''] * 14
        files[2] = str(self.path)
        files[8] = str(Path(self.tempdir.name) / 'reader.log')
        result = input_check.READ_NETCDF('', vrs, commands, files)
        kpoints, energies, velocities, nbands = result[3:7]
        np.testing.assert_allclose(kpoints, grid.reshape(-1, 3))
        np.testing.assert_allclose(energies[..., 0].reshape(-1), energy * sc.physical_constants['Hartree energy'][0])
        self.assertEqual(nbands, 2)
        self.assertEqual(vrs[59], 1)
        expected = n * (energy.reshape(n, n, n)[2, 0, 0] -
                        energy.reshape(n, n, n)[0, 0, 0]) / 2
        expected *= sc.physical_constants['Hartree energy'][0] * 8 * sc.physical_constants['Bohr radius'][0] / (2 * np.pi * sc.hbar)
        self.assertAlmostEqual(velocities[1, 0, 0, 0, 0] / expected, 1)

        input_path = Path(self.tempdir.name) / 'transport.in'
        input_path.write_text('\n'.join([
            'tycalc 4', 'tykpt 1', 'tyeng 3', 'tyerlax 1 7',
            'tstep 1', 'tmin 300', 'tmax 300', 'tempscale 1',
            'kgrdsz 6 6 6', 'chempottype 1', 'fixedchem 0.0',
            'tycpl 0', 'tauconst 1.0e-14', 'elecden 1.0e19',
            f'gsnetcdf {self.path}', 'debug no', '',
        ]))
        original_cwd = os.getcwd()
        os.chdir(self.tempdir.name)
        try:
            with patch.object(input_check, 'CHECKRUNTYPE', return_value=(str(input_path), 1)), \
                    patch.object(input_check, 'logfile', str(Path(self.tempdir.name) / 'cbes.log')), \
                    patch.object(input_check, 'max_core_number', 1), \
                    patch.object(file_manager, 'PRINT_HEADER'), \
                    patch.object(file_manager, 'PRINT_FOOTER'), \
                    patch.object(file_manager, 'ECHO_VAR'), \
                    patch.dict(sys.modules, {'mendeleev': types.ModuleType('mendeleev')}), \
                    patch.object(multiprocessing, 'Pool', ImmediatePool):
                runpy.run_path(str(Path(__file__).resolve().parents[1] / 'src' / 'CBES.py'),
                               run_name='__main__')
                values, flags, filenames, _ = input_check.READ_INPUT(str(input_path))
                values, flags, filenames, *_ = input_check.READ_NETCDF(
                    str(input_path), values, flags, filenames
                )
                for invalid in (0.0, -1.0, float('nan'), float('inf')):
                    values[57] = invalid
                    with self.subTest(tauconst=invalid), self.assertRaises(SystemExit):
                        input_check.PRINT_VARCHECK(flags, values, filenames)
            self.assertTrue(Path('out.condzero').is_file())
            self.assertTrue(np.isfinite(np.loadtxt('out.condzero')).all())
        finally:
            os.chdir(original_cwd)

    def test_rejects_incomplete_grid_and_unsupported_options(self):
        self.create_transport_grid()
        commands = [0] * 22
        commands[2], commands[3], commands[20] = 3, [7], 1
        commands[7:10] = [5, 6, 6]
        files = [''] * 14
        files[2] = str(self.path)
        values = [0.0] * 61
        values[21] = 1e25
        with self.assertRaisesRegex(ValueError, 'complete uniform'):
            input_check.READ_NETCDF('', values, commands, files)
        commands[15] = 2
        with self.assertRaisesRegex(ValueError, 'phonon'):
            input_check.READ_NETCDF('', values, commands, files)

    def test_velocities_use_cartesian_components_for_skew_lattice(self):
        grid, _ = self.create_transport_grid()
        lattice = np.array([[8.0, 0.0, 0.0], [-4.0, 7.0, 0.0], [1.0, 2.0, 9.0]])
        with Dataset(str(self.path), 'a') as ds:
            ds.variables['primitive_vectors'][:] = lattice
        commands = [0] * 22
        commands[2], commands[3], commands[20] = 3, [7], 1
        commands[7:10] = [6, 6, 6]
        values = [0.0] * 61
        values[21] = 1e25
        files = [''] * 14
        files[2] = str(self.path)
        files[8] = str(Path(self.tempdir.name) / 'reader.log')
        velocities = input_check.READ_NETCDF('', values, commands, files)[5]
        frac = grid[1, 2, 3]
        derivative = -6 * 0.002 * np.sin(2 * np.pi * frac) * np.sin(2 * np.pi / 6)
        derivative *= [1, 0.8, 0.6]
        expected = (lattice.T @ derivative * sc.physical_constants['Bohr radius'][0]
                    * sc.physical_constants['Hartree energy'][0] / (2 * np.pi * sc.hbar))
        np.testing.assert_allclose(velocities[1, 2, 3, 0], expected, rtol=1e-10)

    def test_rejects_duplicate_grid_points_and_unknown_band_count(self):
        self.create_transport_grid()
        commands = [0] * 22
        commands[2], commands[3], commands[20] = 3, [7], 1
        commands[7:10] = [6, 6, 6]
        files = [''] * 14
        files[2] = str(self.path)
        values = [0.0] * 61
        values[21] = 1e25
        with Dataset(str(self.path), 'a') as ds:
            ds.variables['reduced_coordinates_of_kpoints'][0] = \
                ds.variables['reduced_coordinates_of_kpoints'][1]
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            input_check.READ_NETCDF('', values, commands, files)
        self.create_transport_grid()
        with Dataset(str(self.path), 'a') as ds:
            ds.variables['number_of_states'][1, 0] = np.ma.masked
        with self.assertRaisesRegex(ValueError, 'known, uniform band count'):
            input_check.READ_NETCDF('', values, commands, files)

    def test_crossing_candidates_include_spin_grid_indices_and_gap(self):
        self.create_transport_grid(n=3, bands=2)
        commands = [0] * 22
        commands[2], commands[3], commands[20] = 3, [7], 1
        commands[4:7] = [1, 300, 300]
        commands[7:10] = [3, 3, 3]
        commands[17] = 1
        values = [0.0] * 61
        values[21] = 1e25
        files = [''] * 14
        files[2] = str(self.path)
        files[8] = str(Path(self.tempdir.name) / 'log')
        files[9] = str(Path(self.tempdir.name) / 'out')
        result = input_check.READ_NETCDF('', values, commands, files)
        candidates = np.loadtxt(files[9] + '.crossing_candidates')
        self.assertEqual(candidates.shape, (54, 16))
        np.testing.assert_array_equal(np.unique(candidates[:, 0]), [1, 2])
        np.testing.assert_allclose(candidates[:, 4:7], (candidates[:, 1:4] + 0.25) / 3)
        np.testing.assert_allclose(candidates[:, 9], 0.005, rtol=1e-10)
        for row in candidates:
            spin, i, j, k = row[:4].astype(int)
            np.testing.assert_allclose(row[10:13], result[5][i, j, k, (spin - 1)*2], atol=1e-7)
            np.testing.assert_allclose(row[13:16], result[5][i, j, k, (spin - 1)*2 + 1], atol=1e-7)
        fits = np.loadtxt(files[9] + '.crossing_fits')
        self.assertEqual(fits.shape, (162, 10))
        np.testing.assert_array_equal(fits[:, 6], np.zeros(162))
        self.assertTrue(np.isnan(fits[:, 7:]).all())
        self.assertIn('can miss crossings between grid points', Path(files[8]).read_text())

    def test_crossing_fit_report_prefers_swap_for_sampled_quadratic_crossing(self):
        self.create_transport_grid(n=11, bands=2)
        with Dataset(str(self.path), 'a') as ds:
            kpoints = ds.variables['reduced_coordinates_of_kpoints'][:]
            x = np.rint(kpoints[:, 0] * 11 - 0.25) - 5
            first = (0.02 * x + 0.0005 * x**2) / 27.211386245988
            second = (-0.01 * x + 0.001 * x**2) / 27.211386245988
            bands = np.sort(np.column_stack((first, second)), axis=1)
            ds.variables['eigenvalues'][:] = np.stack((bands, bands))
        commands = [0] * 22
        commands[2], commands[3], commands[20] = 3, [7], 1
        commands[4:7] = [1, 300, 300]
        commands[7:10] = [11, 11, 11]
        commands[17] = 1
        values = [0.0] * 61
        values[21] = 1e25
        files = [''] * 14
        files[2] = str(self.path)
        files[8] = str(Path(self.tempdir.name) / 'log')
        files[9] = str(Path(self.tempdir.name) / 'out')
        input_check.READ_NETCDF('', values, commands, files)
        fits = np.loadtxt(files[9] + '.crossing_fits')
        match = fits[(fits[:, 0] == 1) & (fits[:, 1] == 5) &
                     (fits[:, 2] == 5) & (fits[:, 3] == 5) & (fits[:, 5] == 0)]
        self.assertEqual(match.shape, (1, 10))
        self.assertEqual(match[0, 6], 3)
        self.assertLess(match[0, 8], 1e-12)
        self.assertGreater(match[0, 7], 0.01)


if __name__ == '__main__':
    unittest.main()
