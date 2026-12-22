"""Grafici del problema 2 generati dai dati numerici, senza immagini del libro."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from . import morris_lecar as ml

INK, BLUE, RED, TEAL, GOLD = "#18314b", "#2860b0", "#bc4136", "#008373", "#ae6800"
COLORS = (INK, GOLD, TEAL, BLUE)
LABEL = {"sech": "Variante sech", "testo": "Formula di p. 531"}
STYLE = {"axes.spines.top": False, "axes.spines.right": False,
         "axes.edgecolor": "#a7b6c3", "axes.labelcolor": INK,
         "axes.titlecolor": INK, "axes.titleweight": "bold", "axes.titlepad": 10,
         "text.color": INK, "xtick.color": INK, "ytick.color": INK,
         "legend.frameon": False, "font.size": 10, "lines.linewidth": 1.8,
         "axes.grid": True, "grid.color": "#e6edf2", "axes.axisbelow": True}


def save(fig, path):
    fig.savefig(path, dpi=160, bbox_inches="tight", pad_inches=0.16, facecolor="white")
    plt.close(fig)


def starts(fig):
    handles = [Line2D([], [], color=c, label=f"V(0) = {v:g} mV")
               for v, c in zip(ml.V_START, COLORS)]
    fig.legend(handles=handles, loc="outside lower center", ncols=4)


def trajectories(path, curves, errors):
    first, panels = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    other, extras = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    first.suptitle("Fig. 8.23  •  Potenziale e piano di fase a corrente nulla", weight="bold")
    other.suptitle("Apertura dei canali del potassio e convergenza numerica", weight="bold")
    t = np.linspace(0, 150, 3001)
    v_grid = np.linspace(-80, 40, 1000)
    eq = ml.equilibrium(0)
    for i, name in enumerate(("sech", "testo")):
        ax, phase = panels[i]
        gate, conv = extras[i]
        for sol, color in zip(curves[name], COLORS):
            v, w = sol.sol(t)
            ax.plot(t, v, color=color)
            phase.plot(v, w, color=color)
            # La freccia individua il verso lungo il ramo di ritorno.
            crossings = np.flatnonzero((v[:-1] > -41) & (v[1:] <= -41))
            if crossings.size:
                j = crossings[0]
                left, right = max(0, j-4), min(len(v)-1, j+4)
                phase.annotate("", xy=(v[right], w[right]), xytext=(v[left], w[left]),
                               arrowprops=dict(arrowstyle="-|>", color=color, mutation_scale=14))
            phase.plot(v[0], w[0], "o", ms=5, mfc="white", mec=color, zorder=5)
            gate.plot(t, w, color=color)
        zoom = ax.inset_axes([.57, .54, .38, .32])
        early = np.linspace(0, .35, 101)
        for sol, color in zip(curves[name][1:3], COLORS[1:3]):
            zoom.plot(early, sol.sol(early)[0], color=color, lw=1.5)
        zoom.tick_params(labelsize=8)
        zoom.set_title("Avvio  ·  t (ms), V (mV)", fontsize=8, pad=3)
        zoom.set_xlim(0, .35)
        ax.axhline(eq[0], ls=":", lw=1.2, color="#687e88")
        ax.text(117, eq[0] + 3, f"{eq[0]:.2f}", ha="right", fontsize=9)
        ax.set(xlim=(0, 120), ylim=(-80, 40), xlabel="t  (ms)", ylabel="V  (mV)")
        ax.set_title(LABEL[name] + "  ·  V(t)", loc="left")
        phase.plot(v_grid, ml.v_nullcline(v_grid), "--", lw=1.4, color="#8649a4",
                   label=r"$\dot V=0$")
        phase.plot(v_grid, ml.w_inf(v_grid), "--", lw=1.4, color=RED, label=r"$\dot w=0$")
        phase.plot(*eq, "o", color="black", ms=6, zorder=6)
        phase.set(xlim=(-80, 40), ylim=(-0.1, 0.5), xlabel="V  (mV)", ylabel="w")
        phase.set_title("Traiettorie e nullcline", loc="left")
        phase.legend(loc="upper left", bbox_to_anchor=(0.075, 1), ncols=2, fontsize=9)
        gate.set(xlim=(0, 150), ylim=(0, 0.47), xlabel="t  (ms)", ylabel="w")
        gate.set_title(LABEL[name] + "  ·  w(t)", loc="left")
        for method, color in (("RK2", RED), ("RK4", BLUE)):
            subset = [r for r in errors if r["modello"] == name and r["metodo"] == method]
            steps = sorted({r["h"] for r in subset})
            e = [max(r["errore_V"] for r in subset if r["h"] == h) for h in steps]
            conv.loglog(steps, e, "o-", color=color, label=method, ms=5)
        conv.set(xlabel="Passo h  (ms)", ylabel="Errore massimo su V  (mV)")
        conv.set_xticks(steps, [f"{h:g}" for h in steps])
        conv.tick_params(axis="x", which="minor", labelbottom=False)
        conv.set_title("Scarto da DOP853 sui quattro casi", loc="left")
        conv.legend()
    starts(first)
    starts(other)
    save(first, path / "figura_8_23.png")
    save(other, path / "fibre_convergenza.png")


def currents(path, rows):
    fig, panels = plt.subplots(2, 2, figsize=(12, 7), layout="constrained",
                               gridspec_kw={"width_ratios": [1.65, 1]})
    fig.suptitle("Estremi a tempi lunghi  •  V(0) = −10 mV, w(0) = 0,014915", weight="bold")
    for (ax, zoom), name in zip(panels, ("sech", "testo")):
        group = [r for r in rows if r["modello"] == name]
        current, lo, hi, eq, late_lo, late_hi = [
            np.array([r[k] for r in group])
            for k in ("I", "V_min", "V_max", "V_eq", "V_min_2800", "V_max_2800")
        ]
        for y, color, label in ((lo, BLUE, "Minimo"), (hi, RED, "Massimo")):
            ax.scatter(current, y, color=color, s=6, label=label)
        ax.plot(current, eq, "--", color=INK, lw=1.2, label="Equilibrio")
        ax.set(xlim=(0, 300), ylim=(-67, 45), ylabel="V  (mV)")
        ax.set_title(LABEL[name] + "  ·  400–800 ms", loc="left")
        ax.legend(loc="lower right", fontsize=9, markerscale=2)
        # Ingrandimento dei transitori immediatamente dopo il regime oscillante.
        oscillating = current[late_hi - late_lo > 1]
        if not oscillating.size or oscillating[-1] == current[-1]:
            zoom.set_axis_off()
            zoom.text(0.5, 0.5, "Margine superiore non osservato",
                      ha="center", transform=zoom.transAxes)
            ax.set_xlabel("I  (µA/cm²)")
            continue
        edge = oscillating[-1] + 1
        mask = (current >= edge) & (current <= edge+4)
        zoom.vlines(current[mask], lo[mask], hi[mask], colors=TEAL, lw=3, label="400–800 ms")
        zoom.scatter(current[mask], lo[mask], color=TEAL, s=22)
        zoom.scatter(current[mask], hi[mask], color=TEAL, s=22)
        zoom.scatter(current[mask], late_lo[mask], color=RED, marker="_", s=180,
                     zorder=4, label="2800–3200 ms")
        zoom.scatter(current[mask], late_hi[mask], color=RED, marker="_", s=180, zorder=4)
        zoom.set_xticks(current[mask])
        zoom.set(xlim=(edge-0.6, edge+4.6), ylabel="V  (mV)")
        zoom.set_title("Effetto del transitorio", loc="left")
        zoom.legend(loc="lower right", fontsize=9)
        for panel in (ax, zoom):
            panel.set_xlabel("I  (µA/cm²)")
    save(fig, path / "fibre_correnti.png")


def stimulation(path, pulses):
    fig, axes = plt.subplots(3, 1, figsize=(11, 7), layout="constrained", sharex=True,
                             gridspec_kw={"height_ratios": [1, 3, 3]})
    fig.suptitle("Risposta ai due impulsi  •  I = 90 µA/cm²", weight="bold")
    axes[0].stairs([p[2] for p in ml.DOUBLE], [0] + [p[1] for p in ml.DOUBLE],
                   color=RED, fill=True, alpha=0.85)
    axes[0].set(ylim=(0, 39), yticks=[0, 30], ylabel="s  (µA/cm²)")
    for a in (100, 470):
        axes[0].text(a+10, 23, f"{a}–{a+5} ms", color=RED)
    for ax, name in zip(axes[1:], ("sech", "testo")):
        for a in (100, 470):
            ax.axvspan(a, a+5, color=RED, alpha=0.16)
        for key, title, color, ls in (("zero", "Nessun impulso", INK, ":"),
                                      ("uno", "Solo il primo", GOLD, "--"),
                                      ("due", "Entrambi", BLUE, "-")):
            for i, sol in enumerate(pulses[name, key]):
                t = np.linspace(sol.t[0], sol.t[-1], int((sol.t[-1]-sol.t[0])*10)+1)
                ax.plot(t, sol.sol(t)[0], ls=ls, color=color, label=title if i == 0 else None)
        ax.set_title(LABEL[name], loc="left")
        ax.set(ylabel="V  (mV)", xlim=(0, 800))
    axes[1].set_ylim(-60, 40)
    axes[2].set(xlabel="t  (ms)", ylim=(-38, -9))
    fig.legend(*axes[1].get_legend_handles_labels(), loc="outside lower center", ncols=3)
    save(fig, path / "fibre_impulsi.png")


def draw(path, curves, errors, rows, pulses, branch, timing):
    with plt.rc_context(STYLE):
        trajectories(path, curves, errors)
        currents(path, rows)
        stimulation(path, pulses)
        regimes(path, branch, pulses["sech", "zero"][0], timing)


def regimes(path, branch, rest, timing):
    fig, (phase, trace) = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
    fig.suptitle("Variante sech  •  I = 90 µA/cm² senza stimoli", weight="bold")
    t = np.linspace(0, 800, 8001)
    for sol, color, label in ((branch, BLUE, "Stato della riga 5"),
                              (rest, GOLD, "Stato della riga 6")):
        v, w = sol.sol(t)
        phase.plot(v, w, color=color)
        phase.plot(v[0], w[0], "o", mec=color, mfc="white")
        trace.plot(t, v, color=color, label=label)
    phase.plot([0, 0], [.01, .235], "--", color=TEAL, lw=1.3, label="Sezione V = 0")
    phase.plot(*ml.equilibrium(90), "o", color=INK, label="Equilibrio")
    phase.set(xlabel="V (mV)", ylabel="w", title="Piano di fase")
    phase.legend(loc="upper right", fontsize=8)
    trace.set(xlabel="t (ms)", ylabel="V (mV)", title="Dipendenza dallo stato iniziale")
    trace.legend(loc="upper right", ncols=2, fontsize=9)
    trace.set_ylim(-56, 49)
    save(fig, path / "fibre_bistabilita.png")

    fig, ax = plt.subplots(figsize=(9, 3.4), layout="constrained")
    ax.axhline(0, color=INK, lw=1)
    for row in timing:
        x, y = row["t2"], row["massimo_tardivo"]
        ax.vlines(x, 0, y, color=TEAL if y > 0 else BLUE)
        ax.plot(x, y, "o", ms=5, color=TEAL if y > 0 else BLUE)
    ax.axvline(470, ls="--", color=RED, label="Tempo assegnato")
    ax.set(xlabel="Inizio del secondo impulso (ms)", ylabel="Massimo di V (mV)",
           title="Sech  •  Risposta tra 300 e 600 ms dopo la fine del secondo impulso",
           ylim=(-34, 43))
    ax.legend(loc="lower right")
    save(fig, path / "fibre_fase.png")
