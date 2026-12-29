"""Bilanci esatti e diagnostica della stabilità per il problema CO₂."""

import numpy as np
from scipy.special import erf

from .model import EMISSION_COMPONENTS, rhs
from .solvers import IntegrationResult


def balances(solution: IntegrationResult, times):
    """Residui con segno rispetto allo stato iniziale effettivo della soluzione."""
    t = np.asarray(times, dtype=float)
    t0 = solution.t[0]
    if not np.all((t >= t0) & (t <= solution.t[-1])):
        raise ValueError("Tempi esterni alla soluzione")
    q = solution.parameters
    p, s, d, a, b = solution.dense(t)
    p0, s0, d0, a0, b0 = solution.y[:, 0]
    integral = sum(
        amp * width * np.sqrt(np.pi) / 2 *
        (erf((t - center) / width) - erf((t0 - center) / width))
        for amp, center, width in EMISSION_COMPONENTS
    )
    rate = 1 / q.vs + 1 / q.vd
    dt = t - t0
    # expm1 preserva la variazione per tempi piccoli. Il limite w=0 è lineare.
    change = ((q.k2 - q.w * (b0 - a0)) * (-np.expm1(-rate*q.w*dt) / q.w)
              if q.w else rate*q.k2*dt)
    return dict(
        carbonio=q.mu2*(p-p0) + q.vs*(s-s0) + q.vd*(d-d0) - q.mu2/q.mu1*integral,
        alcalinita=q.vs*(a-a0) + q.vd*(b-b0),
        differenza_alpha=(b-a) - (b0-a0) - change,
        alpha_s=a - (a0 - q.vd*change/(q.vs+q.vd)),
        alpha_d=b - (b0 + q.vs*change/(q.vs+q.vd)),
    )


def rk4_factor(z):
    """Polinomio di stabilità sull'equazione test y'=lambda*y."""
    return 1 + z*(1 + z*(1/2 + z*(1/6 + z/24)))


def local_modes(solution: IntegrationResult, i):
    """Autovalori del Jacobiano congelato al nodo i, con differenze centrate."""
    t, y = solution.t[i], solution.y[:, i]
    eps = np.cbrt(np.finfo(float).eps) * np.maximum(1, abs(y))
    cols = [(rhs(t, y+e, solution.parameters) - rhs(t, y-e, solution.parameters))/(2*h)
            for e, h in zip(np.diag(eps), eps)]
    return np.linalg.eigvals(np.column_stack(cols))


def stability_row(solution: IntegrationResult, grid, p_ref):
    """Analizza il passo contenente il peggior errore atmosferico campionato."""
    err = abs(solution.dense(grid)[0] - p_ref)
    j = err.argmax()
    i = max(0, np.searchsorted(solution.t, grid[j]) - 1)
    h = solution.t[i+1] - solution.t[i]
    modes = local_modes(solution, i)
    lam = modes[modes.real.argmin()]
    z = h*lam
    return dict(t_errore=grid[j], errore_p=err[j], inizio=solution.t[i], h=h,
                lambda_re=lam.real, lambda_im=lam.imag, amplificazione=abs(rk4_factor(z)),
                amplificazione_due_meta=abs(rk4_factor(z/2))**2)


def spline_peak(solution: IntegrationResult):
    """Massimo della cubica di Hermite di p tra nodi e radici della derivata."""
    spline = solution.p_spline
    if spline is None:
        raise ValueError("Serve l'interpolante cubico di RK4")
    roots = spline.derivative().roots(extrapolate=False)
    times = np.r_[solution.t, roots[np.isfinite(roots)]]
    values = spline(times)
    j = values.argmax()
    return times[j], values[j]


def reduced_check(reference, grid):
    """Sistema a due variabili per i dati del riferimento, senza usare rhs o shallow_equilibrium."""
    from scipy.integrate import solve_ivp
    q = reference.parameters
    if not q.w or not q.k3:
        raise ValueError("La riduzione richiede w e k3 non nulli")
    grid = np.asarray(grid)
    span = tuple(reference.t[[0, -1]])
    if not np.all((grid >= span[0]) & (grid <= span[1])):
        raise ValueError("Griglia esterna al riferimento")

    t0 = span[0]
    p0, s0, d0, a0, b0 = reference.y[:, 0]

    def reconstruct(t, y):
        p, s = y
        dt = t - t0
        delta = (q.k2/q.w - (b0-a0)) * (-np.expm1(-q.w*(1/q.vs+1/q.vd)*dt))
        a = a0 - q.vd*delta/(q.vs+q.vd)
        b = b0 + q.vs*delta/(q.vs+q.vd)
        emitted = sum(c*r*np.sqrt(np.pi)/2*(erf((t-u)/r)-erf((t0-u)/r))
                      for c, u, r in EMISSION_COMPONENTS)
        d = d0 + (q.mu2*(emitted/q.mu1 - (p-p0)) - q.vs*(s-s0))/q.vd
        return np.array([p, s, d, a, b])

    def reduced(t, y):
        p, s, d, a, _ = reconstruct(t, y)
        h = (s - np.sqrt(s*s-q.k3*a*(2*s-a)))/q.k3
        flux = (2*q.k4*h*h/(a-h) - p)/q.d
        source = sum(c*np.exp(-((t-u)/r)**2) for c, u, r in EMISSION_COMPONENTS)
        return [flux + source/q.mu1, (q.w*(d-s)-q.k1-q.mu2*flux)/q.vs]

    sol = solve_ivp(reduced, span, [p0, s0], method="RK45", dense_output=True,
                    events=lambda t, y: reduced(t, y)[0], rtol=1e-13, atol=1e-15, max_step=.5)
    if not sol.success:
        raise RuntimeError(sol.message)
    times = np.r_[t0, sol.t_events[0], span[1]]
    values = sol.sol(times)[0]
    j = values.argmax()
    error = abs(reconstruct(grid, sol.sol(grid)) - reference.dense(grid)).max(axis=1)
    return times[j], values[j], error


def stability_profile(solution):
    """Modi dissipativi ai nodi sinistri di tutti i passi accettati."""
    modes = np.array([local_modes(solution, i) for i in range(solution.accepted_steps)])
    rates = np.sort(-modes.real, axis=1)
    if (np.max(abs(modes.imag)) > 1e-8 or np.max(abs(rates[:, :2])) > 1e-8
            or np.min(rates[:, 2]) <= 1e-8):
        raise ValueError("Spettro diverso dai due modi nulli e tre dissipativi attesi")
    z = -rates[:, -1]*np.diff(solution.t)
    full, half = abs(rk4_factor(z)), abs(rk4_factor(z/2))**2
    ratio = rates[:, -1]/rates[:, 2]
    summary = dict(passi=len(z), lambda_min=-rates[:, -1].max(), z_min=z.min(),
                   R_max=full.max(), R_due_meta_max=half.max(),
                   interi_instabili=int((full > 1).sum()),
                   coppie_instabili=int((half > 1).sum()),
                   rapporto_min=ratio.min(), rapporto_max=ratio.max())
    return summary, 1/rates[:, 2:]


def accuracy(sol, reference, fine, p_ref):
    """Errori massimi su p. I nodi accettati sono specifici del metodo."""
    nodes = abs(sol.y[0] - reference.dense(sol.t)[0])
    error = abs(sol.dense(fine)[0] - p_ref)
    i = error.argmax()
    return dict(E_nodi=nodes.max(), E_fitta=error[i], t_errore=fine[i])


def benchmark(cases, fine, repeats=5):
    """Una prova preliminare e poi ordine ruotato. Tempi in millisecondi."""
    from time import perf_counter_ns
    if repeats < 3:
        raise ValueError("Servono almeno tre misure")
    rows = []
    items = list(cases.items())
    for k in range(repeats+1):
        for (method, control), solve in items:
            start = perf_counter_ns()
            sol = solve()
            middle = perf_counter_ns()
            values = sol.dense(fine)
            end = perf_counter_ns()
            if not np.isfinite(values).all():
                raise ArithmeticError("Soluzione densa non finita")
            del sol, values
            if k:
                rows.append(dict(metodo=method, rtol=None if method == "Eulero esplicito" else control,
                                 h=control if method == "Eulero esplicito" else None, prova=k,
                                 integrazione_ms=(middle-start)/1e6,
                                 valutazione_ms=(end-middle)/1e6,
                                 totale_ms=(end-start)/1e6))
        items = items[1:] + items[:1]
    return rows
