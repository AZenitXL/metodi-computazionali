"""Verifiche analitiche e numeriche del tema 1."""

import unittest

import numpy as np

import gas_serra as gs
from gas_serra import diagnostics as diag
from gas_serra.solvers import _rk4_step


class ModelTests(unittest.TestCase):
    def test_equilibrium_branch(self):
        _, sigma, _, alpha, _ = gs.initial_state()
        h, c, p = gs.shallow_equilibrium(sigma, alpha)
        par = gs.DEFAULT_PARAMETERS
        self.assertAlmostEqual(par.k3*h**2 - 2*sigma*h + alpha*(2*sigma-alpha), 0)
        self.assertLess(h, sigma/par.k3)
        self.assertAlmostEqual(2*c + h, alpha)
        self.assertAlmostEqual(p*c, par.k4*h**2)
        with self.assertRaises(gs.ModelDomainError):
            gs.shallow_equilibrium(0, 0)

    def test_exchange_cancels_in_weighted_balances(self):
        par = gs.DEFAULT_PARAMETERS
        for t in (1000, 2100, 2265, 5000):
            dp, ds, dd, das, dad = gs.rhs(t, gs.initial_state())
            self.assertAlmostEqual(par.vs*das + par.vd*dad, 0)
            self.assertAlmostEqual(par.mu2*dp + par.vs*ds + par.vd*dd,
                                   par.mu2*gs.emissions(t)/par.mu1)


    def test_initial_state(self):
        y = gs.initial_state()
        np.testing.assert_array_equal(y, [1, 2.01, 2.23, 2.2, 2.26])
        y[0] = 0
        self.assertEqual(gs.initial_state()[0], 1)
        self.assertFalse(gs.INITIAL_STATE.flags.writeable)

    def test_equilibrium(self):
        for s, a in [(2.01, 2.2), (2.12, 2.19), (1, 1e-17)]:
            h, c, p = gs.shallow_equilibrium(s, a)
            self.assertGreater(c, 0)
            self.assertGreater(p, 0)
            self.assertAlmostEqual((.997148*h*h - 2*s*h + a*(2*s-a))/a, 0, places=13)
            self.assertAlmostEqual((h+2*c)/a, 1, places=13)
        self.assertAlmostEqual(gs.shallow_equilibrium(2.01, 2.2)[2], 1.08868726177, places=10)
        with self.assertRaises(gs.ModelDomainError):
            gs.shallow_equilibrium(1, 0)

    def test_analytical_rates(self):
        y = [2, 2.12, 2.28, 2.19, 2.26]
        for t in (1000, 1988, 2100, 2265, 5000):
            p, s, d, a, b = gs.rhs(t, y)
            self.assertAlmostEqual(.12*a + 1.23*b, 0, places=15)
            self.assertAlmostEqual(.0495*p+.12*s+1.23*d, 1e-4*gs.emissions(t), places=14)


class SolverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid = np.arange(1000, 5001)
        cls.ref = gs.integrate_scipy("Radau", rtol=1e-11, atol=1e-13)
        cls.rk = gs.integrate_adaptive_rk4(rtol=1e-6, atol=1e-8)

    def test_balances(self):
        for sol, bound in [(self.ref, 1e-9), (self.rk, 1e-7)]:
            for name, res in diag.balances(sol, self.grid).items():
                with self.subTest(method=sol.method, balance=name):
                    self.assertLess(max(abs(res)), bound)

    def test_peak(self):
        peak = gs.find_global_maximum(self.ref, scan_step=1)
        self.assertAlmostEqual(peak.p, 4.18887710, places=7)
        self.assertAlmostEqual(peak.t, 2314.05743, places=4)
        t, p = diag.spline_peak(self.rk)
        self.assertAlmostEqual(t, peak.t, places=3)
        self.assertAlmostEqual(p, peak.p, places=6)

    def test_stability(self):
        self.assertLessEqual(np.diff(self.rk.t).max(), 1)
        ref = self.ref.dense(self.grid)[0]
        self.assertLess(np.max(abs(self.rk.dense(self.grid)[0]-ref)), 1e-6)
        self.assertLess(abs(diag.rk4_factor(-2.78)), 1)
        self.assertGreater(abs(diag.rk4_factor(-2.79)), 1)
        self.assertGreater(abs(diag.rk4_factor(-11/2))**2, 300)

    def test_reduced_system(self):
        time, peak, error = diag.reduced_check(self.ref, self.grid)
        self.assertLess(max(error), 1e-9)
        self.assertAlmostEqual(time, 2314.0574323, places=6)
        self.assertAlmostEqual(peak, 4.18887709682, places=9)

    def test_all_steps(self):
        summary, scales = diag.stability_profile(self.rk)
        self.assertEqual(scales.shape, (self.rk.accepted_steps, 3))
        self.assertTrue(np.all(scales > 0))
        self.assertEqual(summary["interi_instabili"], 0)
        self.assertLess(summary["R_due_meta_max"], 1)
        self.assertGreater(summary["rapporto_max"], 1000)
        self.assertAlmostEqual(summary["lambda_min"], -2.022, places=3)

    def test_dense_errors_and_calls(self):
        fine = np.linspace(1000, 1002, 41)
        row = diag.accuracy(self.rk, self.ref, fine, self.ref.dense(fine)[0])
        self.assertGreater(row["E_fitta"], 5*row["E_nodi"])
        self.assertAlmostEqual(row["t_errore"], 1000.5, delta=.06)
        self.assertEqual(self.rk.rhs_calls, self.rk.nfev)
        self.assertGreaterEqual(self.ref.rhs_calls, self.ref.nfev)

    def test_reduction_uses_reference_data(self):
        ref = gs.integrate_scipy("Radau", t_span=(1900., 1920.),
                                 y0=[1.05, 2.01, 2.22, 2.2, 2.26],
                                 parameters=gs.Parameters(w=.0012), rtol=1e-12, atol=1e-14)
        _, _, errors = diag.reduced_check(ref, np.linspace(1900, 1920, 51))
        self.assertLess(max(errors), 1e-9)
        with self.assertRaises(ValueError):
            diag.reduced_check(ref, [1899])

    def test_benchmark(self):
        cases = {("RK4", 1e-6): lambda: self.rk}
        rows = diag.benchmark(cases, self.grid, 3)
        self.assertEqual(len(rows), 3)
        for r in rows:
            self.assertAlmostEqual(r["totale_ms"], r["integrazione_ms"]+r["valutazione_ms"])

    def test_euler_step_and_interpolation(self):
        y = gs.initial_state()
        sol = gs.integrate_euler(step=.25, t_span=(1000, 1000.375))
        np.testing.assert_array_equal(sol.t, [1000, 1000.25, 1000.375])
        self.assertEqual(sol.nfev, sol.rhs_calls)
        self.assertEqual(sol.nfev, 2)
        np.testing.assert_allclose(sol.y[:, 1], y + .25*gs.rhs(1000, y))
        np.testing.assert_allclose(sol.dense(1000.125), .5*(y + sol.y[:, 1]))
        np.testing.assert_array_equal(sol.dense(sol.t), sol.y)
        with self.assertRaises(ValueError):
            sol.dense(999)

    def test_euler_first_order(self):
        errors = []
        for h in (.0625, .03125, .015625):
            sol = gs.integrate_euler(t_span=(1000, 1002), step=h)
            errors.append(abs(sol.y[0, -1] - self.ref.dense(1002)[0]))
        np.testing.assert_allclose(-np.diff(np.log2(errors)), 1, atol=.05, rtol=0)

    def test_euler_controls(self):
        for kw in (dict(step=0), dict(step=-1), dict(step=np.nan), dict(step=np.inf),
                   dict(t_span=(1, 1)), dict(y0=[1])):
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                gs.integrate_euler(**kw)

    def test_order(self):
        errors = []
        for h in (.25, .125, .0625):
            y = gs.initial_state()
            for t in np.arange(1000, 1005, h):
                y = _rk4_step(gs.rhs, t, y, h)
            errors.append(abs(y[0]-self.ref.dense(1005)[0]))
        np.testing.assert_allclose(-np.diff(np.log2(errors)), 4, atol=.15, rtol=0)

    def test_subinterval(self):
        for sol in (gs.integrate_scipy("Radau", t_span=(1000, 1010)),
                    gs.integrate_adaptive_rk4(t_span=(1000, 1010))):
            self.assertLessEqual(gs.find_global_maximum(sol).t, 1010)
            self.assertEqual(gs.find_global_maximum(sol, t_span=(1000, 1001)).t, 1001)
            with self.assertRaises(ValueError):
                gs.find_global_maximum(sol, t_span=(1000, 1011))

    def test_attempts(self):
        sol = gs.integrate_adaptive_rk4(t_span=(1000, 1000.01), max_attempts=1)
        self.assertEqual(sol.accepted_steps, 1)
        self.assertEqual(sol.nfev, 12)
        with self.assertRaises(RuntimeError):
            gs.integrate_adaptive_rk4(max_attempts=1)

    def test_invalid_controls(self):
        for kw in (dict(min_step=0), dict(rtol=np.nan), dict(first_step=np.inf),
                   dict(max_attempts=0), dict(t_span=(1000, 1000))):
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                gs.integrate_adaptive_rk4(**kw)


class IntegrationTests(unittest.TestCase):
    def test_peak_and_final_value(self):
        # Valori di regressione dalle tabelle del notebook, non osservazioni.
        result = gs.integrate_scipy("Radau", rtol=1e-10, atol=1e-12)
        peak = gs.find_global_maximum(result, scan_step=1.0)
        self.assertAlmostEqual(peak.t, 2314.05743, delta=0.001)
        self.assertAlmostEqual(peak.p, 4.18887710, delta=1e-7)
        self.assertAlmostEqual(result.y[0, -1], 2.47426240, delta=1e-7)
        self.assertGreater(peak.p, max(result.y[0, 0], result.y[0, -1]))

    def test_adaptive_rk4_against_radau(self):
        span = (1900.0, 2300.0)
        times = np.linspace(*span, 41)
        reference = gs.integrate_scipy("Radau", t_span=span, rtol=1e-11, atol=1e-13)
        rk4 = gs.integrate_adaptive_rk4(t_span=span, rtol=1e-9, atol=1e-11)
        np.testing.assert_allclose(rk4.dense(times), reference.dense(times),
                                   rtol=1e-6, atol=1e-8)


if __name__ == "__main__":
    unittest.main()
