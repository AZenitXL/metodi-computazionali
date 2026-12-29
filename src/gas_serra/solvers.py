"""Integrazione e ricerca del massimo atmosferico nel modello della CO₂."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

from .model import (
    DEFAULT_PARAMETERS,
    INITIAL_STATE,
    T_SPAN,
    ModelDomainError,
    Parameters,
    rhs,
)

DenseOutput = Callable[[float | ArrayLike], NDArray[np.float64]]


@dataclass
class IntegrationResult:
    """Soluzione comune a SciPy, Eulero e RK4 con interpolante e contatori del lavoro."""

    method: str
    t: NDArray[np.float64]
    y: NDArray[np.float64]
    dense: DenseOutput
    nfev: int
    njev: int = 0
    nlu: int = 0
    message: str = "success"
    parameters: Parameters = DEFAULT_PARAMETERS
    p_spline: CubicHermiteSpline | None = None

    rhs_calls: int = 0

    @property
    def accepted_steps(self) -> int:
        return int(self.t.size - 1)


@dataclass(frozen=True)
class MaximumResult:
    """Massimo tra estremi temporali e punti stazionari individuati."""

    t: float
    p: float
    stationary_times: tuple[float, ...]
    candidate_times: tuple[float, ...]
    scan_step: float


def integrate_scipy(
    method: str,
    *,
    t_span: tuple[float, float] = T_SPAN,
    y0: ArrayLike = INITIAL_STATE,
    parameters: Parameters = DEFAULT_PARAMETERS,
    rtol: float = 1e-8,
    atol: float = 1e-10,
    max_step: float = np.inf,
) -> IntegrationResult:
    """Integra con solve_ivp e conserva la soluzione densa."""

    calls = 0

    def counted_rhs(t, y):
        nonlocal calls
        calls += 1
        return rhs(t, y, parameters)

    result = solve_ivp(
        counted_rhs,
        t_span,
        np.asarray(y0, dtype=float),
        method=method,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
        dense_output=True,
    )
    if not result.success or result.sol is None:
        raise RuntimeError(f"{method} failed: {result.message}")
    return IntegrationResult(
        method=method,
        t=np.asarray(result.t, dtype=float),
        y=np.asarray(result.y, dtype=float),
        dense=result.sol,
        parameters=parameters,
        nfev=int(result.nfev),
        rhs_calls=calls,
        njev=int(getattr(result, "njev", 0)),
        nlu=int(getattr(result, "nlu", 0)),
        message=str(result.message),
    )


def integrate_euler(
    *,
    step: float = 0.25,
    t_span: tuple[float, float] = T_SPAN,
    y0: ArrayLike = INITIAL_STATE,
    parameters: Parameters = DEFAULT_PARAMETERS,
) -> IntegrationResult:
    """Eulero esplicito a passo fisso, con ultimo passo eventualmente ridotto.

    L'interpolazione lineare usa la stessa pendenza sinistra del passo.
    Non si applica alcun controllo adattivo né correzione dello stato.
    """
    t0, tf = map(float, t_span)
    if not np.isfinite([t0, tf, step]).all() or tf <= t0 or step <= 0 or t0 + step == t0:
        raise ValueError("Occorrono tempi crescenti e un passo positivo rappresentabile.")
    initial = np.asarray(y0, dtype=float)
    if initial.shape != (5,) or not np.isfinite(initial).all():
        raise ValueError("Lo stato iniziale richiede cinque componenti finite.")
    n = int(np.ceil((tf - t0) / step))
    nodes = t0 + step * np.arange(n)
    t = np.append(nodes[nodes < tf], tf)
    if np.any(np.diff(t) <= 0):
        raise ValueError("Passo troppo piccolo per la precisione dei tempi.")
    y = np.empty((5, t.size))
    y[:, 0] = initial
    for i, dt in enumerate(np.diff(t)):
        y[:, i+1] = y[:, i] + dt * rhs(t[i], y[:, i], parameters)
    if not np.isfinite(y[:, -1]).all():
        raise ModelDomainError("Stato finale di Eulero non finito.")

    def dense(times):
        query = np.asarray(times, dtype=float)
        if np.any((query < t0) | (query > tf)):
            raise ValueError("Tempo esterno all'intervallo integrato.")
        return np.array([np.interp(query, t, component) for component in y])

    return IntegrationResult(method="Eulero esplicito", t=t, y=y, dense=dense,
                             parameters=parameters, nfev=t.size-1, rhs_calls=t.size-1)


def _rk4_step(
    fun: Callable[[float, NDArray[np.float64]], NDArray[np.float64]],
    t: float,
    y: NDArray[np.float64],
    h: float,
    k1: NDArray[np.float64] | None = None,
) -> NDArray[np.float64]:
    """Passo RK4 classico con riuso facoltativo della prima derivata."""

    if k1 is None:
        k1 = fun(t, y)
    k2 = fun(t + h / 2.0, y + h * k1 / 2.0)
    k3 = fun(t + h / 2.0, y + h * k2 / 2.0)
    k4 = fun(t + h, y + h * k3)
    return y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def integrate_adaptive_rk4(
    *,
    t_span: tuple[float, float] = T_SPAN,
    y0: ArrayLike = INITIAL_STATE,
    parameters: Parameters = DEFAULT_PARAMETERS,
    rtol: float = 1e-8,
    atol: float = 1e-10,
    first_step: float = 1.0,
    max_step: float = 1.0,
    min_step: float = 1e-10,
    max_attempts: int = 2_000_000,
) -> IntegrationResult:
    """RK4 adattivo con confronto fra passo intero e due semipassi.

    Si accettano i due semipassi se la norma RMS scalata della differenza
    divisa per 15 non supera uno. Interpolazione cubica di Hermite. Il limite
    di un anno è calibrato sul modello assegnato. Passi maggiori possono
    rendere instabili anche i semipassi, come mostrato nel notebook.
    """

    t0, tf = map(float, t_span)
    if not np.isfinite([t0, tf]).all() or not tf > t0:
        raise ValueError("t_span must have an increasing end time.")
    controls = (rtol, atol, first_step, max_step, min_step)
    if not all(0 < x < np.inf for x in controls) or min_step > max_step or max_attempts < 1:
        raise ValueError("Invalid RK4 tolerances, step limits or attempt budget.")

    y = np.asarray(y0, dtype=float).copy()
    if y.shape != (5,):
        raise ValueError(f"Expected a five-component initial state, got {y.shape}.")
    evaluations = 0

    def counted_rhs(t: float, state: NDArray[np.float64]) -> NDArray[np.float64]:
        nonlocal evaluations
        evaluations += 1
        return rhs(t, state, parameters)

    t = t0
    h = min(float(first_step), float(max_step), tf - t0)
    ts = [t]
    ys = [y.copy()]
    derivatives = [counted_rhs(t, y)]

    for _ in range(max_attempts):
        if t >= tf:
            break
        h = min(h, max_step, tf - t)
        if h < min_step or t + h == t:
            raise RuntimeError(
                f"Adaptive RK4 step fell below min_step={min_step:g} at t={t:g}."
            )

        try:
            full = _rk4_step(counted_rhs, t, y, h, derivatives[-1])
            half = _rk4_step(counted_rhs, t, y, h / 2.0, derivatives[-1])
            two_half = _rk4_step(counted_rhs, t + h / 2.0, half, h / 2.0)
            error = (two_half - full) / 15.0
            scale = atol + rtol * np.maximum(np.abs(y), np.abs(two_half))
            error_norm = float(np.sqrt(np.mean((error / scale) ** 2)))
        except ModelDomainError:
            error_norm = np.inf

        if error_norm <= 1.0:
            t = min(tf, t + h)
            y = two_half
            ts.append(t)
            ys.append(y.copy())
            derivatives.append(counted_rhs(t, y))
            if t >= tf:
                break

        if error_norm == 0.0:
            factor = 5.0
        elif np.isfinite(error_norm):
            factor = 0.9 * error_norm ** (-0.2)
            factor = min(5.0, max(0.1, factor))
        else:
            factor = 0.1
        h *= factor
    else:
        raise RuntimeError(f"Adaptive RK4 exceeded {max_attempts} step attempts.")

    if ts[-1] != tf:
        raise RuntimeError(f"Adaptive RK4 stopped at t={ts[-1]}, before t={tf}.")

    t_values = np.asarray(ts, dtype=float)
    y_values = np.asarray(ys, dtype=float)
    derivative_values = np.asarray(derivatives, dtype=float)
    interpolator = CubicHermiteSpline(
        t_values, y_values, derivative_values, axis=0, extrapolate=False
    )

    def dense(times: float | ArrayLike) -> NDArray[np.float64]:
        query = np.asarray(times, dtype=float)
        values = np.asarray(interpolator(query), dtype=float)
        if query.ndim == 0:
            return values
        return np.moveaxis(values, -1, 0)

    return IntegrationResult(
        method="adaptive RK4 (step doubling)",
        t=t_values,
        y=y_values.T,
        dense=dense,
        parameters=parameters,
        p_spline=CubicHermiteSpline(t_values, y_values[:, 0], derivative_values[:, 0],
                                   extrapolate=False),
        nfev=evaluations,
        rhs_calls=evaluations,
        message="Integration completed successfully.",
    )


def find_global_maximum(
    solution: IntegrationResult,
    *,
    parameters: Parameters | None = None,
    t_span: tuple[float, float] | None = None,
    scan_step: float = 0.25,
) -> MaximumResult:
    """Stima il massimo di p su un intervallo contenuto nella soluzione.

    Confronta gli estremi con gli zeri della RHS individuati sulla griglia
    e raffinati con Brent. Cambi multipli di segno nello stesso intervallo
    possono sfuggire. Per il massimo della cubica usare diagnostics.spline_peak.
    """

    start, end = solution.t[[0, -1]]
    t0, tf = (start, end) if t_span is None else map(float, t_span)
    if not start <= t0 < tf <= end:
        raise ValueError("Search interval outside the integrated trajectory.")
    if parameters is None:
        parameters = solution.parameters
    if not 0 < scan_step < np.inf:
        raise ValueError("scan_step must be positive.")
    intervals = int(np.ceil((tf - t0) / scan_step))
    grid = np.linspace(t0, tf, intervals + 1)

    def p_derivative(time: float) -> float:
        return float(rhs(time, solution.dense(time), parameters)[0])

    derivative_values = np.array([p_derivative(time) for time in grid])
    roots: list[float] = []
    for index in range(grid.size - 1):
        left, right = grid[index], grid[index + 1]
        f_left, f_right = derivative_values[index], derivative_values[index + 1]
        if f_left == 0.0:
            roots.append(float(left))
        if f_left < 0 < f_right or f_right < 0 < f_left:
            roots.append(float(brentq(p_derivative, left, right, xtol=1e-10)))
    if derivative_values[-1] == 0.0:
        roots.append(float(tf))

    roots.sort()
    stationary = tuple(
        root
        for index, root in enumerate(roots)
        if index == 0 or abs(root - roots[index - 1]) > 1e-7
    )
    candidates = (t0, *stationary, tf)
    candidate_values = [float(solution.dense(time)[0]) for time in candidates]
    maximum_index = int(np.argmax(candidate_values))
    return MaximumResult(
        t=float(candidates[maximum_index]),
        p=float(candidate_values[maximum_index]),
        stationary_times=stationary,
        candidate_times=tuple(float(time) for time in candidates),
        scan_step=float(scan_step),
    )
