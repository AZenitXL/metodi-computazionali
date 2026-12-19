"""Model from Širca and Horvat, *Computational Methods in Physics*, §8.13.3.

The source does not assign physical units to the numerical model variables or
parameters. Time is given in years in the problem statement and figure.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from numpy.typing import ArrayLike, NDArray


@dataclass(frozen=True)
class Parameters:
    """Numerical constants printed in §8.13.3, p. 527."""

    d: float = 8.64
    mu1: float = 4.95e2
    mu2: float = 4.95e-2
    vs: float = 0.12
    vd: float = 1.23
    w: float = 0.001
    k1: float = 2.19e-4
    k2: float = 6.12e-5
    k3: float = 0.997148
    k4: float = 6.79e-2


DEFAULT_PARAMETERS = Parameters()
STATE_NAMES = ("p", "sigma_s", "sigma_d", "alpha_s", "alpha_d")
INITIAL_STATE = np.array([1.00, 2.01, 2.23, 2.20, 2.26], dtype=float)
T_SPAN = (1000.0, 5000.0)
EMISSION_COMPONENTS = (
    (2.0, 1988.0, 21.0),
    (10.5, 2100.0, 96.0),
    (2.7, 2265.0, 57.0),
)


class ModelDomainError(ValueError):
    """Raised when the printed shallow-ocean equilibrium is not defined."""


def initial_state() -> NDArray[np.float64]:
    """Return a fresh copy of the initial state at t=1000."""

    return INITIAL_STATE.copy()


def emissions(t: ArrayLike) -> float | NDArray[np.float64]:
    r"""Evaluate the Gaussian emission function from §8.13.3, p. 528.

    .. math:: f(t)=\sum_{i=1}^{3} c_i\exp[-(t-t_i)^2/s_i^2].
    """

    times = np.asarray(t, dtype=float)
    result = np.zeros_like(times, dtype=float)
    for amplitude, center, width in EMISSION_COMPONENTS:
        result += amplitude * np.exp(-((times - center) / width) ** 2)
    if result.ndim == 0:
        return float(result)
    return result


def shallow_equilibrium(
    sigma_s: float,
    alpha_s: float,
    parameters: Parameters = DEFAULT_PARAMETERS,
) -> tuple[float, float, float]:
    """Return ``(h_s, c_s, p_s)`` using the branch printed on p. 527.

    The radical requires a nonnegative discriminant and ``p_s`` requires
    ``c_s != 0``. No clipping or alternate root branch is applied.
    """

    sigma_s = float(sigma_s)
    alpha_s = float(alpha_s)
    discriminant = sigma_s**2 - parameters.k3 * alpha_s * (
        2.0 * sigma_s - alpha_s
    )
    if not math.isfinite(discriminant) or discriminant < 0.0:
        raise ModelDomainError(
            "The shallow-ocean equilibrium requires a finite, nonnegative "
            f"radicand; got {discriminant!r}."
        )

    h_s = (sigma_s - math.sqrt(discriminant)) / parameters.k3
    c_s = (alpha_s - h_s) / 2.0
    if not math.isfinite(c_s) or c_s == 0.0:
        raise ModelDomainError(
            "The shallow-ocean equilibrium requires finite c_s != 0; "
            f"got {c_s!r}."
        )
    p_s = parameters.k4 * h_s**2 / c_s
    if not math.isfinite(p_s):
        raise ModelDomainError(
            f"The shallow-ocean equilibrium produced non-finite p_s={p_s!r}."
        )
    return h_s, c_s, p_s


def rhs(
    t: float,
    state: ArrayLike,
    parameters: Parameters = DEFAULT_PARAMETERS,
) -> NDArray[np.float64]:
    """Evaluate the five ODEs in §8.13.3, p. 527.

    State order: ``(p, sigma_s, sigma_d, alpha_s, alpha_d)``. The three
    shallow-ocean quantities are algebraic equilibrium variables.
    """

    values = np.asarray(state, dtype=float)
    if values.shape != (5,):
        raise ValueError(f"Expected a five-component state, got shape {values.shape}.")
    if not np.all(np.isfinite(values)):
        raise ValueError("The state must contain only finite values.")

    p, sigma_s, sigma_d, alpha_s, alpha_d = values
    _, _, p_s = shallow_equilibrium(sigma_s, alpha_s, parameters)
    exchange_sigma = sigma_d - sigma_s
    exchange_alpha = alpha_d - alpha_s

    return np.array(
        [
            (p_s - p) / parameters.d + emissions(t) / parameters.mu1,
            (
                parameters.w * exchange_sigma
                - parameters.k1
                - parameters.mu2 * (p_s - p) / parameters.d
            )
            / parameters.vs,
            (parameters.k1 - parameters.w * exchange_sigma) / parameters.vd,
            (parameters.w * exchange_alpha - parameters.k2) / parameters.vs,
            (parameters.k2 - parameters.w * exchange_alpha) / parameters.vd,
        ],
        dtype=float,
    )
