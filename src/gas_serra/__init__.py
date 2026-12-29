"""Modelli numerici per la CO₂ atmosferica e le fibre muscolari."""

from .model import (
    DEFAULT_PARAMETERS,
    EMISSION_COMPONENTS,
    INITIAL_STATE,
    STATE_NAMES,
    T_SPAN,
    ModelDomainError,
    Parameters,
    emissions,
    initial_state,
    rhs,
    shallow_equilibrium,
)
from .solvers import (
    IntegrationResult,
    MaximumResult,
    find_global_maximum,
    integrate_adaptive_rk4,
    integrate_euler,
    integrate_scipy,
)

__all__ = [
    "DEFAULT_PARAMETERS",
    "EMISSION_COMPONENTS",
    "INITIAL_STATE",
    "STATE_NAMES",
    "T_SPAN",
    "IntegrationResult",
    "MaximumResult",
    "ModelDomainError",
    "Parameters",
    "emissions",
    "find_global_maximum",
    "initial_state",
    "integrate_adaptive_rk4",
    "integrate_euler",
    "integrate_scipy",
    "rhs",
    "shallow_equilibrium",
]
