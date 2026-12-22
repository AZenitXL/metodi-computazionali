"""Esperimenti della Tab. 8.1. Dalla radice del progetto: python -m gas_serra.fibre"""

import csv
from pathlib import Path

import numpy as np

from . import fibre_solvers as fs
from . import morris_lecar as ml


def initial_conditions():
    """Righe 1–4. Verifica gli errori sui nodi comuni distanti 1 ms."""
    peaks, errors, curves = [], [], {}
    y0 = np.array([ml.V_START, [ml.W_START] * 4])
    for name, b in ml.KINETICS.items():
        sols = [fs.reference(y, 0, b, 0, 150) for y in y0.T]
        curves[name] = sols
        for v, sol in zip(ml.V_START, sols):
            peaks.append(dict(modello=name, V0=v, **fs.extrema(sol),
                              V150=sol.y[0, -1], w150=sol.y[1, -1], nfev=sol.nfev))
        ref = np.stack([s.sol(np.arange(151)).T for s in sols], axis=2)
        for method, step, stages in (("RK2", fs.rk2, 2), ("RK4", fs.rk4, 4)):
            previous = None
            for h in (1, 0.5, 0.25, 0.125, 0.0625):
                t, y = fs.fixed(y0, 0, b, 150, h, step)
                err = np.abs(y[::round(1/h)] - ref).max(axis=0)
                dense = np.stack([sol.sol(t)[0] for sol in sols], axis=1)
                all_nodes = np.max(abs(y[:, 0] - dense), axis=0)
                for j, v in enumerate(ml.V_START):
                    tp, vp = fs.sampled_peak(t, y[:, 0, j])
                    ex = fs.extrema(sols[j])
                    order = "" if previous is None else np.log2(previous[0, j] / err[0, j])
                    errors.append(dict(modello=name, V0=v, metodo=method, h=h,
                                       passi=len(t)-1, nfev_per_traiettoria=stages*(len(t)-1),
                                       errore_V=err[0, j], errore_w=err[1, j], ordine_V=order,
                                       errore_V_nodi=all_nodes[j], delta_picco=vp-ex["V_max"],
                                       delta_t_picco=tp-ex["t_max"]))
                previous = err
    return curves, peaks, errors


def current_scan():
    """Riga 5. Confronta passo, finestra e durata. Nessuna continuazione in I."""
    rows, checks = [], []
    for name, b in ml.KINETICS.items():
        (base, late), w_range = fs.scan(b, 0.05, [(400, 800), (600, 800)])
        (coarse,), _ = fs.scan(b, 0.1, [(400, 800)])
        (long, tail), _ = fs.scan(b, 0.1, [(2800, 3200), (3000, 3200)])
        for i, current in enumerate(ml.CURRENTS):
            v, w = ml.equilibrium(current)
            alpha = np.max(np.linalg.eigvals(ml.jacobian_at_rest(current, b, state=(v, w))).real)
            rows.append(dict(modello=name, I=current, V_eq=v, w_eq=w, max_Re_lambda=alpha,
                             V_min=base[i, 0], V_max=base[i, 1],
                             V_min_600=late[i, 0], V_max_600=late[i, 1],
                             V_min_2800=long[i, 0], V_max_2800=long[i, 1],
                             scarto_passo=max(abs(base[i] - coarse[i])),
                             scarto_finestra=max(abs(base[i] - late[i])),
                             scarto_estensione=max(abs(base[i] - long[i])),
                             scarto_coda=max(abs(long[i] - tail[i]))))
        # Verifica indipendente dell'interpolazione, anche ai margini dei regimi.
        indices = [0, 90, 94, 95, 150, 207, 208, 300] if b else [0, 88, 89, 90, 150, 216, 217, 300]
        for i in indices:
            sol = fs.reference((-10, ml.W_START), i, b, 0, 800)
            ref = fs.extrema(sol, 400, 800)
            checks.append(dict(modello=name, I=i, **ref,
                               errore_min=abs(base[i, 0] - ref["V_min"]),
                               errore_max=abs(base[i, 1] - ref["V_max"]),
                               w_min_intera_scansione=w_range[0], w_max_intera_scansione=w_range[1]))
    return rows, checks


def stimuli():
    """Riga 6, più le prove di controllo con uno e zero impulsi."""
    curves, summary = {}, []
    for name, b in ml.KINETICS.items():
        for label, protocol in (("due", ml.DOUBLE), ("uno", ml.SINGLE), ("zero", ml.CONTROL)):
            segments = fs.stimulate(b, protocol)
            curves[name, label] = segments
            for a, z in ((100, 470), (470, 800)):
                candidates, positive = [], []
                for sol in segments:
                    left, right = max(a, sol.t[0]), min(z, sol.t[-1])
                    if left >= right:
                        continue
                    candidates.append(fs.extrema(sol, left, right))
                    # Conta massimi strettamente interni, escludendo i salti.
                    roots = sol.t_events[0]
                    for t in roots[(roots > left) & (roots < right)]:
                        v, w = sol.sol(t)
                        # Con V'=0, V'' = -g_K (V-V_K) w'/C.
                        if v > 0 and ml.w_inf(v) > w:
                            positive.append(t)
                low = min(candidates, key=lambda x: x["V_min"])
                high = max(candidates, key=lambda x: x["V_max"])
                summary.append(dict(modello=name, impulsi=label, inizio=a, fine=z,
                                    V_min=low["V_min"], t_min=low["t_min"],
                                    V_max=high["V_max"], t_max=high["t_max"],
                                    picchi_positivi=len(positive),
                                    tempi_picchi=" ".join(f"{t:.6f}" for t in positive),
                                    V800=segments[-1].y[0, -1], w800=segments[-1].y[1, -1]))
    return curves, summary


def second_pulse(single, starts=np.arange(420, 531, 5)):
    """Sech. Stato dal controllo a impulso singolo, tempi locali da fine impulso."""
    starts = np.asarray(starts)
    if starts.ndim != 1 or not np.all((starts >= single.t[0]) & (starts <= single.t[-1])):
        raise ValueError("Tempi esterni al tratto a corrente di base")
    initial = single.sol(starts)
    peaks = []
    for h in (.1, .05):
        _, pulse = fs.fixed(initial, 120, 0, 5, h)
        t, after = fs.fixed(pulse[-1], 90, 0, 600, h)
        peaks.append(fs.envelope(after[t >= 300, 0])[:, 1])
    return [dict(t2=t2, V_prima=v, w_prima=w, massimo_tardivo=fine,
                 scarto_passo=abs(fine-coarse))
            for t2, (v, w), fine, coarse in zip(starts, initial.T, peaks[1], peaks[0])]


def poincare():
    """Ritorni della riga 5 e differenze centrate sulla sezione in salita."""
    returns, slopes = [], []
    for h in (.5, .25):
        t, w = fs.crossings((-10., ml.W_START), 1100, h)
        if len(t) < 5:
            raise ArithmeticError("Troppi pochi attraversamenti")
        for i in range(len(t)):
            returns.append(dict(h_max=h, n=i+1, t=t[i], w=w[i],
                                periodo=t[i]-t[i-1] if i else "",
                                delta_w=w[i]-w[i-1] if i else ""))
        center = w[-1]
        for eps in (1e-3, 1e-4, 1e-5, 1e-6):
            low, high = [fs.crossings((0., center+d), 140, h)[1][0]
                         for d in (-eps, eps)]
            slopes.append(dict(h_max=h, epsilon=eps, w_star=center, P_meno=low,
                               P_piu=high, derivata=(high-low)/(2*eps)))
    return returns, slopes


def save_table(path, rows):
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(output="results"):
    """Rigenera solo i prodotti del tema 2 e restituisce le tabelle in memoria."""
    from . import fibre_plots

    path = Path(output)
    path.mkdir(parents=True, exist_ok=True)
    curves, peaks, errors = initial_conditions()
    rows, checks = current_scan()
    pulses, summary = stimuli()
    timing = second_pulse(pulses["sech", "uno"][-1])
    branch = fs.reference((-10, ml.W_START), 90, 0, 0, 800)
    returns, slopes = poincare()
    tables = dict(ritorni=returns, poincare=slopes, fase=timing, estremi=peaks, convergenza=errors, correnti=rows,
                  verifiche=checks, impulsi=summary)
    for label, data in tables.items():
        save_table(path / f"fibre_{label}.csv", data)
    fibre_plots.draw(path, curves, errors, rows, pulses, branch, timing)
    return tables


if __name__ == "__main__":
    run()
    print("Tema 2 completato. Tabelle e figure in results/")
