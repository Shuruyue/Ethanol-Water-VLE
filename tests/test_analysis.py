"""Tests for excess property calculations and azeotrope detection."""

import unittest

import numpy as np

from analysis import (
    AzeotropePoint,
    compute_excess_curves,
    compute_gamma_curves,
    compute_isothermal_excess_curves,
    excess_gibbs_energy,
    excess_enthalpy,
    excess_heat_capacity,
    find_azeotrope,
)
from models import NRTLParams, gamma_ideal, gamma_nrtl
from parameter_store import load_system_parameters
from solver import compute_txy


class TestExcessGibbsEnergy(unittest.TestCase):
    """Validate excess Gibbs energy calculations."""

    def setUp(self):
        system = load_system_parameters("ethanol_water_1atm")
        self.nrtl = system.nrtl
        self.T_K = 351.38  # ~78.2 deg C

    def test_boundary_near_zero(self):
        """GE should be near zero at composition boundaries."""
        ge_low = excess_gibbs_energy(0.001, self.T_K, self.nrtl)
        ge_high = excess_gibbs_energy(0.999, self.T_K, self.nrtl)
        self.assertLess(abs(ge_low), 50.0)
        self.assertLess(abs(ge_high), 50.0)

    def test_positive_at_midpoint(self):
        """GE must be positive at x1=0.5 for ethanol-water (positive deviation)."""
        ge = excess_gibbs_energy(0.5, self.T_K, self.nrtl)
        self.assertGreater(ge, 0.0)

    def test_formula_consistency(self):
        """GE = RT * sum(xi * ln(gamma_i))."""
        from math import log
        x1 = 0.4
        g1, g2 = gamma_nrtl(x1, self.T_K, self.nrtl)
        ge_expected = 8.314462618 * self.T_K * (x1 * log(g1) + (1 - x1) * log(g2))
        ge = excess_gibbs_energy(x1, self.T_K, self.nrtl)
        self.assertAlmostEqual(ge, ge_expected, places=6)


class TestExcessEnthalpy(unittest.TestCase):
    """Validate excess enthalpy calculations."""

    def setUp(self):
        system = load_system_parameters("ethanol_water_1atm")
        self.nrtl = system.nrtl
        self.T_K = 351.38

    def test_finite_at_midpoint(self):
        """HE must be a finite number."""
        he = excess_enthalpy(0.5, self.T_K, self.nrtl)
        self.assertTrue(np.isfinite(he))

    def test_matches_gibbs_helmholtz_finite_difference(self):
        """Analytic HE equals -R T^2 d(GE/RT)/dT taken by central difference of GE."""
        h = 1e-3
        for x1 in (0.1, 0.3, 0.5, 0.8):
            ge_rt = lambda T: excess_gibbs_energy(x1, T, self.nrtl) / (8.314462618 * T)  # noqa: E731
            he_fd = -8.314462618 * self.T_K**2 * (ge_rt(self.T_K + h) - ge_rt(self.T_K - h)) / (2.0 * h)
            he = excess_enthalpy(x1, self.T_K, self.nrtl)
            self.assertAlmostEqual(he, he_fd, delta=1e-4 * max(1.0, abs(he_fd)))


class TestExcessHeatCapacity(unittest.TestCase):
    """Validate excess heat capacity calculations."""

    def setUp(self):
        system = load_system_parameters("ethanol_water_1atm")
        self.nrtl = system.nrtl
        self.T_K = 351.38

    def test_finite_across_composition(self):
        """CPE must be finite for all compositions."""
        for x1 in np.linspace(0.05, 0.95, 20):
            cpe = excess_heat_capacity(float(x1), self.T_K, self.nrtl)
            self.assertTrue(np.isfinite(cpe), f"CPE not finite at x1={x1}")


class TestIsothermalCurves(unittest.TestCase):
    """Validate isothermal excess curve arrays."""

    def test_array_lengths(self):
        system = load_system_parameters("ethanol_water_1atm")
        x = np.linspace(0.05, 0.95, 30)
        ge, he, cpe = compute_isothermal_excess_curves(x, 78.2, system.nrtl)
        self.assertEqual(len(ge), 30)
        self.assertEqual(len(he), 30)
        self.assertEqual(len(cpe), 30)


class TestGammaCurves(unittest.TestCase):
    """Validate gamma curve arrays."""

    def test_array_lengths(self):
        system = load_system_parameters("ethanol_water_1atm")
        x = np.linspace(0.05, 0.95, 25)
        g1, g2 = compute_gamma_curves(x, 78.2, system.nrtl)
        self.assertEqual(len(g1), 25)
        self.assertEqual(len(g2), 25)
        self.assertTrue(np.all(g1 > 0))
        self.assertTrue(np.all(g2 > 0))


class TestAzeotropeDetection(unittest.TestCase):
    """Validate azeotrope detection against literature."""

    def setUp(self):
        self.system = load_system_parameters("ethanol_water_1atm")

    def test_azeotrope_exists_at_1atm(self):
        """Ethanol-water should have an azeotrope at 1 atm."""
        x_grid = np.linspace(0.01, 0.99, 200)
        x, y, T = compute_txy(
            pressure_kpa=101.325,
            component_1=self.system.component_1.antoine,
            component_2=self.system.component_2.antoine,
            gamma_fn=gamma_nrtl,
            gamma_params=self.system.nrtl,
            x_grid=x_grid,
        )
        azeo = find_azeotrope(x, y, T, tolerance=0.01)
        self.assertIsNotNone(azeo)

    def test_azeotrope_composition(self):
        """Azeotrope should be near x1 = 0.894 (literature value)."""
        x_grid = np.linspace(0.01, 0.99, 200)
        x, y, T = compute_txy(
            pressure_kpa=101.325,
            component_1=self.system.component_1.antoine,
            component_2=self.system.component_2.antoine,
            gamma_fn=gamma_nrtl,
            gamma_params=self.system.nrtl,
            x_grid=x_grid,
        )
        azeo = find_azeotrope(x, y, T, tolerance=0.01)
        self.assertAlmostEqual(azeo.x1, 0.894, delta=0.03)

    def test_azeotrope_temperature(self):
        """Azeotrope temperature should be near 78.15 degC (literature)."""
        x_grid = np.linspace(0.01, 0.99, 200)
        x, y, T = compute_txy(
            pressure_kpa=101.325,
            component_1=self.system.component_1.antoine,
            component_2=self.system.component_2.antoine,
            gamma_fn=gamma_nrtl,
            gamma_params=self.system.nrtl,
            x_grid=x_grid,
        )
        azeo = find_azeotrope(x, y, T, tolerance=0.01)
        self.assertAlmostEqual(azeo.temperature_c, 78.15, delta=1.0)

    def test_no_azeotrope_below_tolerance(self):
        """With very tight tolerance, we might not find azeotrope on coarse grid."""
        x = np.array([0.1, 0.5, 0.9])
        y = np.array([0.3, 0.7, 0.95])
        T = np.array([90.0, 82.0, 79.0])
        azeo = find_azeotrope(x, y, T, tolerance=0.001)
        self.assertIsNone(azeo)

    def _curve(self, gamma_fn, params, x_grid, pressure_kpa=101.325):
        return compute_txy(
            pressure_kpa=pressure_kpa,
            component_1=self.system.component_1.antoine,
            component_2=self.system.component_2.antoine,
            gamma_fn=gamma_fn,
            gamma_params=params,
            x_grid=x_grid,
        )

    def test_ideal_solution_has_no_azeotrope(self):
        """Near the pure-ethanol end y1 - x1 is small; that is not an azeotrope."""
        x, y, T = self._curve(gamma_ideal, None, np.linspace(0.01, 0.99, 80))
        self.assertLess(abs(y[-1] - x[-1]), 0.01)  # the case that used to be reported at x1 = 0.99
        self.assertIsNone(find_azeotrope(x, y, T, tolerance=0.01))

    def test_zeotropic_nrtl_has_no_azeotrope(self):
        """A weakly non-ideal NRTL set without a y = x crossing gives None."""
        params = NRTLParams(alpha12=0.3, alpha21=0.3, a12=0.0, b12=0.0, a21=0.5, b21=0.0)
        x, y, T = self._curve(gamma_nrtl, params, np.linspace(0.01, 0.99, 70))
        self.assertTrue(np.all(y > x))
        self.assertIsNone(find_azeotrope(x, y, T, tolerance=0.01))

    def test_grid_with_pure_ends(self):
        """x1 = 0 and 1 have y1 = x1 exactly but are not azeotropes."""
        x, y, T = self._curve(gamma_nrtl, self.system.nrtl, np.linspace(0.0, 1.0, 101))
        azeo = find_azeotrope(x, y, T, tolerance=0.01)
        self.assertIsNotNone(azeo)
        self.assertAlmostEqual(azeo.x1, 0.897, delta=0.005)

    def test_azeotrope_on_a_grid_point(self):
        """y1 = x1 exactly at an interior grid point is found without a sign change."""
        x = np.array([0.2, 0.5, 0.8])
        y = np.array([0.4, 0.5, 0.82])
        T = np.array([82.0, 80.0, 81.0])
        azeo = find_azeotrope(x, y, T, tolerance=1e-6)
        self.assertIsNotNone(azeo)
        self.assertEqual(azeo.x1, 0.5)
        self.assertEqual(azeo.temperature_c, 80.0)

    def test_interpolated_azeotrope_crossing(self):
        """Crossing between grid points should return an interpolated azeotrope."""
        x = np.array([0.40, 0.60])
        y = np.array([0.45, 0.55])  # y-x: +0.05 -> -0.05, crossing at x=0.5
        T = np.array([81.0, 79.0])
        azeo = find_azeotrope(x, y, T, tolerance=1e-6)
        self.assertIsNotNone(azeo)
        self.assertAlmostEqual(azeo.x1, 0.5, places=8)
        self.assertAlmostEqual(azeo.y1, 0.5, places=8)
        self.assertAlmostEqual(azeo.temperature_c, 80.0, places=8)
        self.assertAlmostEqual(azeo.abs_error, 0.0, places=12)


if __name__ == "__main__":
    unittest.main()
