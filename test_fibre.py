"""Verifiche ripetibili del tema 2. Eseguire python -m unittest -v test_fibre."""

import math
import unittest
from unittest.mock import patch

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
                np.testing.assert_allclose(ml.rhs((v, w), current, b), expected, atol=1e-14, rtol=0)
        self.assertEqual(ml.tau_w(2, ml.KINETICS["testo"]), 0.5)
        self.assertEqual(ml.tau_w(2, ml.KINETICS["sech"]), 1.0)

    def test_nullclines_and_domain(self):
        np.testing.assert_allclose(ml.equilibrium(0), [-60.8553822, .014915025], atol=1e-7, rtol=0)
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
                np.testing.assert_allclose(ml.jacobian_at_rest(current, b), approx, atol=1e-8, rtol=0)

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

    def test_invalid_steps(self):
        for h in (1e9, np.inf, np.nan, 0, -1):
            with self.subTest(h=h), self.assertRaises(ValueError):
                fs.steps(1, h)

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

    def test_plot_without_oscillations_or_crossings(self):
        from pathlib import Path
        from types import SimpleNamespace
        from gas_serra import fibre_plots as plots

        def flat(t):
            return np.full_like(t, -60), np.full_like(t, .015)

        models = ml.KINETICS.keys()
        rows = [dict(modello=name, I=i, V_min=-60, V_max=-60, V_eq=-60,
                     V_min_2800=-60, V_max_2800=-60) for name in models for i in (0, 1)]
        errors = [dict(modello=name, metodo=m, h=h, errore_V=h**2)
                  for name in models for m in ("RK2", "RK4") for h in (.5, 1)]
        curves = {name: [SimpleNamespace(sol=flat)] * 4 for name in models}
        with patch.object(plots, "save", side_effect=lambda fig, path: plots.plt.close(fig)) as save:
            plots.currents(Path("."), rows)
            plots.trajectories(Path("."), curves, errors)
            self.assertEqual(save.call_count, 3)

    def test_unique_equilibrium(self):
        self.assertGreater(ml.equilibrium_slope_bound(), 1.47)
        roots = [ml.equilibrium(i)[0] for i in ml.CURRENTS]
        self.assertTrue(np.all(np.diff(roots) > 0))

    def test_peak_interpolation(self):
        t = np.arange(6.)
        np.testing.assert_allclose(fs.sampled_peak(t, 3-(t-2.2)**2), (2.2, 3))
        self.assertEqual(fs.sampled_peak(t, -t), (0, 0))

    def test_poincare(self):
        from gas_serra import fibre
        returns, slopes = fibre.poincare()
        for h in (.5, .25):
            rows = [r for r in returns if r["h_max"] == h]
            self.assertEqual(len(rows), 11)
            self.assertAlmostEqual(rows[-1]["periodo"], 102.72716533, places=6)
            self.assertAlmostEqual(rows[-1]["w"], .18535154, places=7)
            self.assertLess(abs(rows[-1]["delta_w"]), 1e-10)
            for r in rows:
                self.assertGreater(ml.rhs((0., r["w"]), 90, 0)[0], 0)
        for r in slopes:
            self.assertAlmostEqual(r["derivata"], .00015594, delta=1e-7)
            self.assertLess(r["P_meno"], r["w_star"])
            self.assertGreater(r["P_piu"], r["w_star"])
        with self.assertRaises(RuntimeError):
            fs.crossings((0., .18535), 1., .5)

    def test_phase_response(self):
        from gas_serra import fibre
        single = fs.stimulate(0, ml.SINGLE)[-1]
        rows = fibre.second_pulse(single, [465, 470, 475, 480, 485])
        for r in rows:
            t = r["t2"]
            stim = fs.reference(single.sol(t), 120, 0, t, t+5)
            after = fs.reference(stim.y[:, -1], 90, 0, t+5, t+605)
            peak = fs.extrema(after, t+305)["V_max"]
            self.assertAlmostEqual(r["massimo_tardivo"], peak, delta=1e-4)
            self.assertEqual(peak < 0, 470 <= t <= 480)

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
