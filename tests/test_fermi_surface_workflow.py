import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

import numpy as np
import scipy.constants as sc

SRC = Path(__file__).resolve().parents[1] / 'src'
sys.path.insert(0, str(SRC))

import file_manager
import grid_config
import input_check
import parallel_calls
import transport_coeffs


class FermiSurfaceWorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.original_cwd = os.getcwd()
        os.chdir(self.temp_dir.name)

    def tearDown(self):
        os.chdir(self.original_cwd)
        self.temp_dir.cleanup()

    def test_spin_polarized_grid_runs_through_transport_output(self):
        grid_size = 6
        fractional = np.arange(grid_size) / grid_size
        kx, ky, kz = np.meshgrid(fractional, fractional, fractional, indexing='ij')
        band_up = 0.002 * (
            np.cos(2 * np.pi * kx)
            + 0.8 * np.cos(2 * np.pi * ky)
            + 0.6 * np.cos(2 * np.pi * kz)
        )
        eigenvalues_ha = np.stack(
            [band_up, band_up + 0.0002], axis=0
        )[..., np.newaxis]
        real_lattice = np.diag([4.0, 4.0, 4.0])
        reciprocal_lattice = np.diag([np.pi / 2.0] * 3)
        grid_path = Path(self.temp_dir.name) / 'fermi_surface.npz'
        np.savez(
            grid_path,
            eigenvalues_ha=eigenvalues_ha,
            reciprocal_lattice_ang_inv=reciprocal_lattice,
            real_lattice_ang=real_lattice,
        )

        input_path = Path(self.temp_dir.name) / 'mode5.in'
        input_path.write_text(
            '\n'.join([
                'tycalc 5',
                'tykpt 1',
                'tyeng 7',
                'tyerlax 1 7',
                'tstep 1',
                'tmin 300',
                'tmax 300',
                'tempscale 1',
                f'kgrdsz {grid_size} {grid_size} {grid_size}',
                'primlat general',
                'fixedchem 0.0',
                'chempottype 1',
                'tycpl 0',
                'tauconst 1.0e-12',
                'elecden 1.0e19',
                f'fsgridloc {grid_path}',
                'debug no',
                '',
            ])
        )
        log_path = Path(self.temp_dir.name) / 'cbes.log'
        with patch.object(input_check, 'logfile', str(log_path)), \
                patch.object(input_check, 'max_core_number', 1), \
                patch.dict(sys.modules, {'mendeleev': types.ModuleType('mendeleev')}):
            vrs, commands, filesin, _ = input_check.READ_INPUT(str(input_path))

        (vrs, commands, filesin, kpt, energies, velocities, nbands,
         phonon_energies, phonon_velocities, qbands) = \
            input_check.READ_FERMI_SURFACE_GRID(str(input_path), vrs, commands, filesin)
        with patch.object(file_manager, 'ECHO_VAR'):
            input_check.PRINT_VARCHECK(commands, vrs, filesin)

        self.assertEqual(nbands, 2)
        self.assertEqual(qbands, 0)
        self.assertEqual(phonon_energies, [])
        self.assertEqual(phonon_velocities, [])
        self.assertEqual(vrs[59], 1.0)
        self.assertEqual(commands[14], [])
        self.assertEqual(commands[15], 0)
        self.assertAlmostEqual(vrs[21] / 1e25, 1.0)
        self.assertEqual(kpt.shape, (grid_size ** 3, 3))
        self.assertEqual(energies.shape, (grid_size, grid_size, grid_size, 2))
        self.assertEqual(velocities.shape, energies.shape + (3,))
        self.assertAlmostEqual(vrs[58], 64.0 * sc.angstrom ** 3)
        expected_dedfrac = grid_size * (
            band_up[2, 0, 0] - band_up[0, 0, 0]
        ) / 2.0 * 27.211386245988 * sc.eV
        expected_velocity_x = (
            expected_dedfrac * (2.0 / np.pi) * sc.angstrom / sc.hbar
        )
        self.assertAlmostEqual(
            velocities[1, 0, 0, 0, 0] / expected_velocity_x, 1.0, places=12
        )

        chemical_potential = parallel_calls.chemical_calc(
            vrs, commands, kpt, energies, nbands, filesin
        )
        np.testing.assert_array_equal(chemical_potential, [0.0])
        with patch.object(file_manager, 'Print_out'):
            electron_grid = grid_config.GRID_CONFIGT(
                vrs, commands, kpt, energies, velocities, nbands,
                chemical_potential[0], filesin
            )
        phonon_grid = grid_config.PHON_GRID_CONFIGT(
            vrs, commands, kpt, phonon_energies, phonon_velocities,
            qbands, filesin
        )
        self.assertEqual(phonon_grid.shape, (0, 11))
        self.assertGreater(electron_grid.shape[0], 30)

        onsager0, onsager1 = parallel_calls.T_internal(
            vrs, commands, filesin, kpt, electron_grid, phonon_grid,
            phonon_energies, [], chemical_potential, nbands, qbands, 0
        )
        self.assertTrue(np.isfinite(onsager0).all())
        self.assertGreater(onsager0[0, 0, 0], 0.0)
        self.assertFalse(np.allclose(np.diag(onsager0[0]), np.diag(onsager0[0])[0]))
        self.assertTrue(np.isfinite(onsager1).all())

        transport_coeffs.TRANSPORT_COEFFS(
            vrs, commands, chemical_potential,
            onsager0[np.newaxis, ...], onsager1[np.newaxis, ...], filesin
        )
        self.assertTrue(Path('out.condzero').is_file())
        self.assertTrue(Path('out.chempot').is_file())


if __name__ == '__main__':
    unittest.main()
