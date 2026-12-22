"""Morris–Lecar, Širca e Horvat, 3ª ed., §8.13.5, pp. 530–532.

Lo stato è (V, w). Il parametro b distingue il testo dalla variante di
Ermentrout e Rinzel, Appendix A, eq. (37). Le funzioni accettano anche array.
"""

import numpy as np
from scipy.optimize import brentq

V1, V2, V3, V4 = -1.2, 18.0, 2.0, 30.0
G_CA, G_K, G_L = 4.4, 8.0, 2.0
V_CA, V_K, V_L = 120.0, -84.0, -60.0
PHI, C = 0.04, 20.0

KINETICS = {"testo": 1.0, "sech": 0.0}
V_START = (-16.0, -14.0, -13.9, -10.0)
W_START = 0.014915
CURRENTS = np.arange(301)
PULSE_START = (-26.59, 0.129)
PULSE_BIAS = 90.0
# (inizio, fine, incremento di corrente). Lo stato è continuo ai bordi.
DOUBLE = ((0, 100, 0), (100, 105, 30), (105, 470, 0),
          (470, 475, 30), (475, 800, 0))
SINGLE = DOUBLE[:2] + ((105, 800, 0),)
CONTROL = ((0, 800, 0),)


def m_inf(v):
    return 0.5 * (1 + np.tanh((v - V1) / V2))


def w_inf(v):
    return 0.5 * (1 + np.tanh((v - V3) / V4))


def tau_w(v, b):
    """Fattore nella seconda ODE. b=1 a p. 531, b=0 per la sech."""
    return 1 / (b + np.cosh((v - V3) / (2 * V4)))


def drive(v, current):
    """Corrente totale imposta meno le correnti di calcio e perdita."""
    return current - G_CA * m_inf(v) * (v - V_CA) - G_L * (v - V_L)


def rhs(state, current, b):
    """Derivate con corrente totale I+s costante sul tratto considerato."""
    v, w = state
    dv = (drive(v, current) - G_K * w * (v - V_K)) / C
    dw = PHI * (w_inf(v) - w) / tau_w(v, b)
    return np.array([dv, dw])


def v_nullcline(v, current=0.0):
    """w per cui dV/dt=0. A V=V_K va verificata l'equazione originale."""
    if np.any(np.asarray(v) == V_K):
        raise ValueError("Nullclina esplicita non definita a V = V_K")
    return drive(v, current) / (G_K * (v - V_K))


def equilibrium(current):
    """Intersezione delle nullcline nel dominio della Tab. 8.1."""
    def balance(v):
        return drive(v, current) - G_K * w_inf(v) * (v - V_K)

    v = brentq(balance, V_K, V_CA, xtol=1e-13)
    return np.array([v, w_inf(v)])


def jacobian_at_rest(current, b, *, state=None):
    """Jacobiano analitico all'equilibrio. Il termine con tau' si annulla."""
    v, w = equilibrium(current) if state is None else state
    m = m_inf(v)
    dm = 2 * m * (1 - m) / V2
    dw = 2 * w * (1 - w) / V4
    rate = PHI / tau_w(v, b)
    return np.array([
        [(-G_CA * (dm * (v - V_CA) + m) - G_K * w - G_L) / C,
         -G_K * (v - V_K) / C],
        [rate * dw, -rate],
    ])


def equilibrium_slope_bound(n=20400):
    """Limite inferiore per la derivata della corrente di equilibrio su [V_K,V_CA]."""
    v, step = np.linspace(V_K, V_CA, n+1, retstep=True)
    m, w = m_inf(v), w_inf(v)
    slope = (G_L + G_CA*(m + 2*m*(1-m)*(v-V_CA)/V2)
             + G_K*(w + 2*w*(1-w)*(v-V_K)/V4))
    # Per ciascuna sigmoide |u'| <= 1/(2a), |u''| <= 1/a².
    curvature = sum(g*(1/a + (V_CA-V_K)/a**2) for g, a in ((G_CA, V2), (G_K, V4)))
    return slope.min() - curvature*step/2
