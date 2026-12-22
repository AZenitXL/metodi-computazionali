"""Modello di Širca e Horvat, §8.13.3. Tempo in anni, altre unità non specificate."""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from numpy.typing import ArrayLike, NDArray


@dataclass(frozen=True)
class Parameters:
    """Costanti numeriche del §8.13.3, pagina 527."""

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
INITIAL_STATE.setflags(write=False)
T_SPAN = (1000.0, 5000.0)
EMISSION_COMPONENTS = (
    (2.0, 1988.0, 21.0),
    (10.5, 2100.0, 96.0),
    (2.7, 2265.0, 57.0),
)


class ModelDomainError(ValueError):
    """Equilibrio superficiale fuori dal dominio del modello."""


def initial_state() -> NDArray[np.float64]:
    """Copia indipendente dello stato iniziale a t=1000."""

    return INITIAL_STATE.copy()


def emissions(t: ArrayLike) -> float | NDArray[np.float64]:
    """Somma delle tre gaussiane emissive del §8.13.3, pagina 528."""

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
    """Restituisce (h_s, c_s, p_s) per il ramo con segno meno di pagina 527.

    Il dominio fisico considerato richiede 0 < k3 <= 1 e c_s diverso da zero.
    Le forme razionalizzate preservano il ramo senza troncare il radicando.
    """

    sigma_s = float(sigma_s)
    alpha_s = float(alpha_s)
    k = parameters.k3
    if not 0 < k <= 1:
        raise ModelDomainError("Expected 0 < k3 <= 1 for the physical model.")
    # Somma di quadrati, equivalente alla forma del testo.
    discriminant = (1 - k) * sigma_s**2 + k * (sigma_s - alpha_s)**2
    if not math.isfinite(discriminant) or discriminant < 0.0:
        raise ModelDomainError(
            "The shallow-ocean equilibrium requires a finite, nonnegative "
            f"radicand; got {discriminant!r}."
        )

    root = math.sqrt(discriminant)
    # Razionalizzare solo quando si sottraggono termini dello stesso segno.
    if sigma_s > 0:
        h_s = alpha_s * (2 * sigma_s - alpha_s) / (sigma_s + root)
    else:
        h_s = (sigma_s - root) / k
    gap = sigma_s - k * alpha_s
    if gap > 0:
        c_s = (1 - k) * alpha_s**2 / (2 * (root + gap))
    else:
        c_s = (root - gap) / (2 * k)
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
    """Cinque derivate del §8.13.3 in ordine p, sigma_s, sigma_d, alpha_s, alpha_d."""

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
