"""Checks of the response kernel's physical scaling and symmetry."""
import unittest
import numpy as np
from theory_predictions.linear_mark import primary_response
from theory_predictions.full_linear import secondary_band, normalization
from theory_predictions.audit_pairings import secondary
from theory_predictions.spherical_primary import spectra


class ResponseTest(unittest.TestCase):
    def test_zero_lensing_and_zero_output(self):
        ell = np.arange(41, dtype=float)
        tt = 1 / (ell + 1)**2
        pp = np.ones_like(ell) * 1e-8
        args = (5, 0.01, 80, 128)
        self.assertEqual(primary_response(10, tt, pp * 0, *args), 0)
        self.assertEqual(primary_response(0, tt, pp, *args), 0)

    def test_temperature_amplitude_and_lensing_scaling(self):
        ell = np.arange(41, dtype=float)
        tt = 1 / (ell + 1)**2
        pp = np.ones_like(ell) * 1e-8
        args = (5, 0.01, 80, 128)
        value = primary_response(10, tt, pp, *args)
        self.assertGreater(value, 0)
        self.assertAlmostEqual(primary_response(10, 7 * tt, pp, *args) / value, 1.0, places=12)
        self.assertAlmostEqual(primary_response(10, tt, 3 * pp, *args) / value, 3.0, places=12)

    def test_secondary_scaling(self):
        ell = np.arange(41, dtype=float)
        tt = 1 / (ell + 1)**2
        pp = 1e-8 / (np.arange(81) + 1)**3
        args = (5, 0.01, 14, 3)
        value = secondary_band(10, 11, tt, pp, *args)
        self.assertGreater(value, 0)
        self.assertAlmostEqual(secondary_band(10, 11, 7 * tt, pp, *args) / value, 1, places=12)
        self.assertAlmostEqual(secondary_band(10, 11, tt, 3 * pp, *args) / value, 3, places=12)
        self.assertEqual(secondary_band(10, 11, tt, pp * 0, *args), 0)

    def test_secondary_coordinate_change(self):
        # Independent annulus-annulus and annulus-diagonal parameterizations.
        ell = np.arange(41, dtype=float)
        tt = 1 / (ell + 1)**2
        pp = 1e-8 / (np.arange(81) + 1)**3
        old = np.array([secondary(10, tt, pp, 5, 0.01, power=18, seed=i) for i in range(4)])
        new = np.array([secondary_band(10, 11, tt, pp, 5, 0.01, 18, i) for i in range(4)])
        error = np.sqrt((old.var(ddof=1) + new.var(ddof=1)) / 4)
        self.assertLess(abs(old.mean() - new.mean()), 5 * error)

    def test_normalization_without_smoothing(self):
        ell = np.arange(41, dtype=float)
        tt = 1 / (ell + 1)**2
        variance, denom, var_a, window = normalization(tt, 5, 0)
        self.assertAlmostEqual(denom, 2 * variance)
        self.assertTrue(np.all(window == 1))
        self.assertGreater(var_a, 0)

    def test_spherical_single_shell_gaunt_coefficient(self):
        # Only ell=2 is retained. (2 2 2;0 0 0)^2 = 2/35.
        # R_2/A = (12/7) W_2/(1+W_2), including the two lensing legs.
        sigma = 0.1
        tt = np.array([0., 0., 3.])
        pp = np.array([0., 0., 1.])
        _, primary, gaussian = spectra(tt, pp, 2, sigma, 2)
        w = np.exp(-3 * sigma**2)
        self.assertAlmostEqual(primary[2], ((12 / 7) * w / (1 + w))**2, places=12)
        self.assertEqual(primary[1], 0)
        # Same Gaunt coefficient fixes the Wick contribution independently.
        V = 15 / (4 * np.pi)
        A = V * (1 + w)
        expected_wick = (2 * 9 * w**2 * 25 / (4 * np.pi) * (2 / 35)) / A**2
        expected_linear = V * 3 * (1 + w)**2 / A**2
        self.assertAlmostEqual(gaussian[2], expected_wick + expected_linear, places=12)


if __name__ == "__main__":
    unittest.main()
