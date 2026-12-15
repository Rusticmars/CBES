import multiprocessing
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np

SRC = Path(__file__).resolve().parents[1] / 'src'
sys.path.insert(0, str(SRC))

import file_manager
import grid_config
import input_check
import parallel_calls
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


class DataModeDispatchTests(unittest.TestCase):
    def test_json_and_netcdf_modes_reach_transport_output(self):
        program = SRC / 'CBES.py'
        for mode, reader_name in ((3, 'READ_JSON'), (4, 'READ_NETCDF')):
            with self.subTest(tycalc=mode):
                commands = [0] * 22
                commands[0] = mode
                commands[4] = 1
                commands[7:10] = [2, 2, 2]
                commands[19] = 1
                vrs = [0.0] * 61
                filesin = [''] * 14
                filesin[8] = 'test.log'
                filesin[9] = 'test-output'
                kpoints = np.zeros((8, 3))
                energies = np.zeros((2, 2, 2, 1))
                velocities = np.ones((2, 2, 2, 1, 3))
                phonon_energies = np.ones((2, 2, 2, 1))
                phonon_velocities = np.ones((2, 2, 2, 1, 3))
                onsager = np.zeros((1, 6, 3, 3))
                reader_result = (
                    vrs, commands, filesin, kpoints, energies, velocities, 1,
                    phonon_energies, phonon_velocities, 1
                )
                calls = []

                with patch.object(input_check, 'CHECKRUNTYPE', return_value=('input', 1)), \
                        patch.object(input_check, 'READ_INPUT',
                                      return_value=(vrs, commands, filesin, 0)), \
                        patch.object(file_manager, 'PRINT_HEADER'), \
                        patch.object(input_check, 'PRINT_VARCHECK'), \
                        patch.object(input_check, reader_name,
                                      return_value=reader_result) as read_data, \
                        patch.object(parallel_calls, 'chemical_calc',
                                     return_value=np.array([0.0])), \
                        patch.object(grid_config, 'GRID_CONFIGT',
                                     return_value=np.ones((40, 11))), \
                        patch.object(grid_config, 'PHON_GRID_CONFIGT',
                                     return_value=np.ones((40, 11))), \
                        patch.object(transport_coeffs, 'T_LOOP',
                                     return_value=(onsager, onsager)), \
                        patch.object(transport_coeffs, 'TRANSPORT_COEFFS',
                                     side_effect=lambda *args: calls.append('transport')), \
                        patch.object(file_manager, 'PRINT_FOOTER',
                                     side_effect=lambda *args: calls.append('footer')), \
                        patch.object(multiprocessing, 'Pool', ImmediatePool):
                    runpy.run_path(str(program), run_name='__main__')

                read_data.assert_called_once()
                self.assertEqual(calls, ['transport', 'footer'])


if __name__ == '__main__':
    unittest.main()
