import unittest

from src.input_check import get_tycalc_mode


class TycalcModeTests(unittest.TestCase):
    def test_model_modes_select_the_model_workflow(self):
        self.assertEqual(get_tycalc_mode(1), 'model')
        self.assertEqual(get_tycalc_mode(2), 'model')

    def test_data_modes_select_their_workflows(self):
        self.assertEqual(get_tycalc_mode(3), 'json')
        self.assertEqual(get_tycalc_mode(4), 'netcdf')
        self.assertEqual(get_tycalc_mode(5), 'fermi_surface')

    def test_unsupported_modes_are_not_mapped(self):
        self.assertIsNone(get_tycalc_mode(0))
        self.assertIsNone(get_tycalc_mode(-1))
        self.assertIsNone(get_tycalc_mode(6))


if __name__ == '__main__':
    unittest.main()
