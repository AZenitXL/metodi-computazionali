"""Verifiche del modello atmosfera–oceano. Eseguire python -m unittest -v test_co2."""

import unittest

import numpy as np

import gas_serra as gs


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
