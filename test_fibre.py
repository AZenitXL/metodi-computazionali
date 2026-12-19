"""Verifiche ripetibili del tema 2. Eseguire python -m unittest -v test_fibre."""

import math
import unittest

import numpy as np

from gas_serra import fibre_solvers as fs
from gas_serra import morris_lecar as ml


class ModelTests(unittest.TestCase):
    def test_equations_independent_form(self):
        # Trascrizione scalare equivalente con funzioni logistiche.
        for v, w, current in [(-13.9, .014915, 0), (-26.59, .129, 120), (25, .4, 90)]:
            calcium = 4.4 * (120-v) / (1 + math.exp(-(v+1.2)/9))
            potassium = 8 * w * (-84-v)
            gate = 1 / (1 + math.exp((2-v)/15))
            for b in (0, 1):
                expected = [(current + calcium + potassium - 2*(v+60))/20,
                            (gate-w) * (b + math.cosh((v-2)/60))/25]
                np.testing.assert_allclose(ml.rhs((v, w), current, b), expected, atol=1e-14)
        self.assertEqual(ml.tau_w(2, ml.KINETICS["testo"]), 0.5)
        self.assertEqual(ml.tau_w(2, ml.KINETICS["sech"]), 1.0)

    def test_nullclines_and_domain(self):
        np.testing.assert_allclose(ml.equilibrium(0), [-60.8553822, .014915025], atol=1e-7)
        with self.assertRaises(ValueError):
            ml.v_nullcline(ml.V_K)
        self.assertGreater(ml.drive(ml.V_K, 0), 0)
        for current in ml.CURRENTS:
            eq = ml.equilibrium(current)
            self.assertAlmostEqual(ml.v_nullcline(eq[0], current), eq[1], places=11)
            for b in (0, 1):
                np.testing.assert_allclose(ml.rhs(eq, current, b), 0, atol=1e-12)

    def test_jacobian(self):
        for current in (0, 90, 150, 300):
            y = ml.equilibrium(current)
            for b in (0, 1):
                approx = np.column_stack([
                    (ml.rhs(y+d, current, b) - ml.rhs(y-d, current, b)) / 2e-5
                    for d in 1e-5 * np.eye(2)
                ])
                np.testing.assert_allclose(ml.jacobian_at_rest(current, b), approx, atol=1e-8)

    def test_physical_interval(self):
        v = np.linspace(-84, 120, 500)
        for b in (0, 1):
            self.assertTrue(np.all(ml.tau_w(v, b) > 0))
            self.assertTrue(np.all(ml.rhs((v, 0), 0, b)[1] >= 0))
            self.assertTrue(np.all(ml.rhs((v, 1), 0, b)[1] <= 0))
        with self.assertRaises(ArithmeticError):
            fs.check_state(np.array([0, -0.01]))


class NumericalTests(unittest.TestCase):
    def test_extrema_with_endpoints_and_vertex(self):
        t = np.arange(6.0)
        v = np.column_stack((t, 2-(t-2.3)**2, np.ones_like(t)))
        np.testing.assert_allclose(fs.envelope(v), [[0, 5], [2-2.7**2, 2], [1, 1]])
        with self.assertRaises(ValueError):
            fs.steps(5, 0.3)

    def test_nearby_initial_states_and_step_refinement(self):
        for b, expected in [(1, [-13.282502, -13.086541]), (0, [-5.725305, 24.515850])]:
            for v, peak in zip((-14, -13.9), expected):
                y0 = (v, ml.W_START)
                ref = fs.reference(y0, 0, b, 0, 150)
                fine = fs.reference(y0, 0, b, 0, 150, 0.25)
                self.assertAlmostEqual(fs.extrema(ref)["V_max"], peak, places=5)
                for key, value in fs.extrema(ref).items():
                    self.assertAlmostEqual(fs.extrema(fine)[key], value, places=7)
                for method, order in [(fs.rk2, 2), (fs.rk4, 4)]:
                    errors = []
                    for h in (0.125, 0.0625):
                        t, y = fs.fixed(y0, 0, b, 150, h, method)
                        errors.append(np.max(abs(y[::round(1/h), 0] - ref.sol(np.arange(151))[0])))
                    self.assertAlmostEqual(np.log2(errors[0]/errors[1]), order, delta=0.15)

    def test_scan_matches_adaptive_integration(self):
        for b in (0, 1):
            (bounds,), _ = fs.scan(b, 0.1, [(400, 800)], currents=[90, 150])
            for i, current in enumerate((90, 150)):
                sol = fs.reference((-10, ml.W_START), current, b, 0, 800)
                ex = fs.extrema(sol, 400, 800)
                np.testing.assert_allclose(bounds[i], [ex["V_min"], ex["V_max"]],
                                           atol=1e-4, rtol=0)

    def test_double_pulse_and_control(self):
        self.assertEqual(ml.DOUBLE, ((0, 100, 0), (100, 105, 30), (105, 470, 0),
                                    (470, 475, 30), (475, 800, 0)))
        for b in (0, 1):
            segments = fs.stimulate(b)
            for first, second in zip(segments, segments[1:]):
                np.testing.assert_array_equal(first.y[:, -1], second.y[:, 0])
            sol = segments[2]
            roots = sol.t_events[0]
            self.assertEqual(np.count_nonzero(sol.sol(roots)[0] > 0), 4 if b == 0 else 0)
            self.assertLess(fs.extrema(segments[-1])["V_max"], 0)
            single = fs.stimulate(b, ml.SINGLE)[-1]
            self.assertEqual(fs.extrema(single, 470, 800)["V_max"] > 0, b == 0)
            # Controllo a passo fisso su ciascun tratto, inclusi i salti.
            y = ml.PULSE_START
            for (a, z, extra), seg in zip(ml.DOUBLE, segments):
                t, path = fs.fixed(y, 90+extra, b, z-a, 0.05)
                np.testing.assert_allclose(path, seg.sol(t+a).T, rtol=0, atol=5e-5)
                y = path[-1]


if __name__ == "__main__":
    unittest.main()
