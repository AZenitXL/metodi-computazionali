"""Integratori ed estremi per il problema 2. Tutti i tempi sono in ms."""

import numpy as np
from scipy.integrate import solve_ivp

from . import morris_lecar as ml


def rk2(y, h, current, b):
    """Runge–Kutta esplicito del punto medio."""
    return y + h * ml.rhs(y + 0.5 * h * ml.rhs(y, current, b), current, b)


def rk4(y, h, current, b):
    """Runge–Kutta classico del quarto ordine."""
    k1 = ml.rhs(y, current, b)
    k2 = ml.rhs(y + 0.5 * h * k1, current, b)
    k3 = ml.rhs(y + 0.5 * h * k2, current, b)
    k4 = ml.rhs(y + h * k3, current, b)
    return y + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6


def steps(duration, h):
    if h <= 0 or duration <= 0 or not np.isclose(duration / h, round(duration / h),
                                                 rtol=0, atol=1e-8):
        raise ValueError("Il passo deve dividere la durata del tratto")
    return round(duration / h)


def check_state(y):
    if not np.isfinite(y).all() or np.min(y[1]) < 0 or np.max(y[1]) > 1:
        raise ArithmeticError("Stato non finito o frazione w fuori da [0,1]")


def fixed(y0, current, b, duration, h, step=rk4):
    """Traiettoria a passo fisso, anche per più stati iniziali in colonne."""
    n = steps(duration, h)
    y = np.empty((n + 1, *np.shape(y0)))
    y[0] = y0
    for i in range(n):
        y[i + 1] = step(y[i], h, current, b)
    check_state(y.swapaxes(0, 1))
    return np.linspace(0, duration, n + 1), y


def reference(y0, current, b, start, end, max_step=0.5):
    """Soluzione adattiva DOP853 su un singolo tratto regolare.

    Cerca gli estremi anche tra due campioni. La verifica con un altro
    metodo e il dimezzamento del passo massimo sono controlli empirici.
    """
    def fun(t, y):
        return ml.rhs(y, current, b)

    def stationary(t, y):
        return fun(t, y)[0]

    sol = solve_ivp(fun, (start, end), y0, method="DOP853", dense_output=True,
                    rtol=1e-12, atol=1e-14, max_step=max_step, events=stationary)
    if not sol.success:
        raise RuntimeError(sol.message)
    check_state(sol.y)
    return sol


def extrema(sol, start=None, end=None):
    """Estremi di V sulla soluzione densa, includendo i due bordi."""
    a = sol.t[0] if start is None else start
    z = sol.t[-1] if end is None else end
    if not sol.t[0] <= a < z <= sol.t[-1]:
        raise ValueError("Finestra esterna al tratto integrato")
    roots = sol.t_events[0]
    times = np.r_[a, roots[(roots > a) & (roots < z)], z]
    voltage = sol.sol(times)[0]
    i, j = voltage.argmin(), voltage.argmax()
    return dict(V_min=voltage[i], t_min=times[i], V_max=voltage[j], t_max=times[j])


def stimulate(b, protocol=ml.DOUBLE, max_step=0.5):
    """Riavvia l'integratore a ogni salto della corrente esterna."""
    y = ml.PULSE_START
    segments = []
    for a, z, extra in protocol:
        sol = reference(y, ml.PULSE_BIAS + extra, b, a, z, max_step)
        segments.append(sol)
        y = sol.y[:, -1]
    return segments


def envelope(voltage):
    """Minimi e massimi per colonna, con vertice parabolico su tre nodi.

    Per ogni estremo interno si usa il vertice del polinomio interpolante
    solo se è compreso fra i nodi adiacenti. Restano candidati anche i bordi.
    """
    left, mid, right = voltage[:-2], voltage[1:-1], voltage[2:]
    turns = ((mid >= left) & (mid > right)) | ((mid <= left) & (mid < right))
    rows, cols = np.nonzero(turns)
    a, m, c = (arr[rows, cols] for arr in (left, mid, right))
    d2 = (a - m) + (c - m)
    vertex = m - (c - a)**2 / (8 * d2)
    lo, hi = voltage.min(axis=0), voltage.max(axis=0)
    np.minimum.at(lo, cols, vertex)
    np.maximum.at(hi, cols, vertex)
    return np.column_stack((lo, hi))


def scan(b, h, windows, currents=ml.CURRENTS):
    """RK4 simultaneo per correnti indipendenti, sempre dalla riga 5.

    Memorizza V dal primo estremo sinistro all’ultimo estremo destro. Restituisce una matrice
    [V_min, V_max] per finestra e gli estremi di w sull'intero percorso.
    """
    current = np.asarray(currents, dtype=float)
    y = np.repeat([[-10.0], [ml.W_START]], current.size, axis=1)
    bounds = [(steps(a, h) if a else 0, steps(z, h)) for a, z in windows]
    if any(a >= z for a, z in bounds):
        raise ValueError("Finestra vuota")
    first = min(a for a, _ in bounds)
    last = max(z for _, z in bounds)
    voltage = np.empty((last - first + 1, current.size))
    w_lo = w_hi = ml.W_START
    for i in range(last + 1):
        if i:
            y = rk4(y, h, current, b)
        check_state(y)
        w_lo = min(w_lo, y[1].min())
        w_hi = max(w_hi, y[1].max())
        if i >= first:
            voltage[i - first] = y[0]
    return [envelope(voltage[a-first:z-first+1]) for a, z in bounds], (w_lo, w_hi)
