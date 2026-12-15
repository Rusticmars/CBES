import os
import multiprocessing
from pathlib import Path
import runpy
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
import input_check
import transport_coeffs


class ImmediateResult:
    def __init__(self, function, args):
        self.value = function(*args)

    def get(self):
        return self.value


class ImmediatePool:
    def __init__(self, processes):
        self.processes = processes

    def apply_async(self, function, args):
        return ImmediateResult(function, args)

    def map(self, function, values):
        return [function(value) for value in values]

    def close(self):
        pass

    def join(self):
        pass


class ScientificRegressionTests(unittest.TestCase):
    def test_linear_and_log_temperature_sweeps_include_both_endpoints(self):
        command = [None] * 18
        command[4:7] = [3, 100, 900]

        command[17] = 1
        self.assertEqual(
            [transport_coeffs.get_temperature(command, i) for i in range(3)],
            [100.0, 500.0, 900.0],
        )

        command[5:7] = [10, 1000]
        command[17] = 2
        np.testing.assert_allclose(
            [transport_coeffs.get_temperature(command, i) for i in range(3)],
            [10.0, 100.0, 1000.0],
        )

    def test_temperature_sweep_rejects_invalid_ranges_and_indices(self):
        command = [None] * 18
        command[4:7] = [3, 0, 10]
        command[17] = 2
        with self.assertRaisesRegex(ValueError, 'positive bounds'):
            transport_coeffs.get_temperature(command, 0)
        with self.assertRaises(IndexError):
            transport_coeffs.get_temperature(command, 3)

    def test_onsager_conductivity_matches_anisotropic_analytical_sum(self):
        temperature = 300.0
        chemical_potential = 0.0
        volume = 2.5e-28
        spin_degeneracy = 1.0
        tau = 2.0e-14
        energies = np.array([-0.01, 0.02, 0.005])
        velocities = np.array([
            [1.0e5, 2.0e5, 0.0],
            [0.0, 1.5e5, 2.0e5],
            [2.0e5, 0.0, 1.0e5],
        ])
        grid = np.zeros((len(energies), 11))
        grid[:, 3] = energies * sc.eV
        grid[:, 4:7] = velocities
        commands = [0] * 22
        commands[7:10] = [1, len(energies), 1]
        commands[10] = 'general'
        vrs = [0.0] * 60
        vrs[58] = volume
        vrs[59] = spin_degeneracy

        with tempfile.TemporaryDirectory() as workdir:
            log_path = str(Path(workdir) / 'cbes.log')
            filesin = [''] * 10
            filesin[8] = log_path
            with patch.object(file_manager, 'Print_out'):
                actual = transport_coeffs.OnsagerT(
                    vrs, commands, grid, np.zeros((0, 11)),
                    np.full((len(energies), 1), tau), np.zeros((0, 1)),
                    filesin, temperature, chemical_potential
                )

        beta = 1.0 / (sc.k * temperature)
        fermi_derivative = -beta * np.exp(beta * energies * sc.eV) / (
            np.exp(beta * energies * sc.eV) + 1.0
        ) ** 2
        expected = np.zeros((3, 3))
        for velocity, derivative in zip(velocities, fermi_derivative):
            expected += (
                np.outer(velocity, velocity)
                * tau
                * derivative
                * sc.elementary_charge ** 2
                * spin_degeneracy
                / (len(energies) * volume)
            )
        np.testing.assert_allclose(actual[0], -expected, rtol=1e-13, atol=0.0)
        self.assertNotEqual(actual[0, 0, 1], 0.0)
        self.assertFalse(np.allclose(np.diag(actual[0]), actual[0, 0, 0]))

    def test_model_modes_generate_electron_and_phonon_data_and_transport(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            original_cwd = os.getcwd()
            os.chdir(temp_dir)
            try:
                for tycalc in (1, 2):
                    with self.subTest(tycalc=tycalc):
                        input_path = Path(temp_dir) / f'model-{tycalc}.in'
                        input_path.write_text('\n'.join([
                            f'tycalc {tycalc}',
                            'tykpt 1',
                            'tyeng 4',
                            'tyerlax 1 7',
                            'tstep 1',
                            'tmin 300',
                            'tmax 300',
                            'tempscale 1',
                            'kgrdsz 10 10 10',
                            'primlat cubic',
                            'alat 4 4 4',
                            'typrlax 1 5',
                            'tyengph 3',
                            'egaptype 1',
                            'chempottype 1',
                            'fixedchem 0.01',
                            'tycpl 0',
                            'E1test 1.1',
                            'E2test 0.0',
                            'Ptest 0.1 0.1 0.1',
                            'enggap 1.1',
                            'valpha 0.0004',
                            'vbeta 600',
                            'tauconst 2.0e-14',
                            'elecden 1.0e19',
                            'debug no',
                            '',
                        ]))
                        log_path = Path(temp_dir) / f'model-{tycalc}.log'
                        for output_file in Path(temp_dir).glob('out.*'):
                            output_file.unlink()
                        with patch.object(
                                input_check, 'CHECKRUNTYPE',
                                return_value=(str(input_path), 1)), \
                                patch.object(input_check, 'logfile', str(log_path)), \
                                patch.object(input_check, 'max_core_number', 1), \
                                patch.object(file_manager, 'PRINT_HEADER'), \
                                patch.object(file_manager, 'PRINT_FOOTER'), \
                                patch.object(file_manager, 'ECHO_VAR'), \
                                patch.dict(
                                    sys.modules,
                                    {'mendeleev': types.ModuleType('mendeleev')}
                                ), \
                                patch.object(multiprocessing, 'Pool', ImmediatePool):
                            runpy.run_path(
                                str(SRC / 'CBES.py'), run_name='__main__'
                            )

                        self.assertTrue(
                            Path('out.condzero').is_file(),
                            msg=f'expected transport output; found {list(Path(".").iterdir())}'
                        )
                        self.assertTrue(Path('out.onsagercofs').is_file())
                        self.assertTrue(Path('out.chempot').is_file())
            finally:
                os.chdir(original_cwd)
