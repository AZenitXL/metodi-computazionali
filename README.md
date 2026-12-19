# Metodi computazionali in fisica

Due problemi di dinamica descritti da equazioni differenziali. Il primo studia il ritardo tra le emissioni e il massimo della CO₂ atmosferica. Il secondo esamina come una variazione di 0,1 mV del potenziale iniziale possa cambiare la risposta di una fibra muscolare.

| Analisi | Apri il notebook | Esplora i risultati |
| --- | --- | --- |
| 1 · Atmosfera e oceano | [CO₂ e combustibili fossili](notebooks/01_problema1_co2.ipynb) | [Figura 8.20](results/figura_8_20.png) · [Tabelle](results/README.md#atmosfera-e-oceano) |
| 2 · Eccitabilità | [Fibre muscolari](notebooks/02_problema2_fibre.ipynb) | [Figura 8.23](results/figura_8_23.png) · [Esperimenti](results/README.md#fibre-muscolari) |

**Presentazione del tema 1** · [Quando raggiunge il picco la CO₂ in atmosfera?](presentazione/CO2-e-combustibili-fossili.pdf) · [Canva con note del relatore](https://www.canva.com/d/PPYZP4vBEj4dvzV) · 15 slide, 10 minuti.

## Cosa mostrano le simulazioni

### CO₂ atmosferica

Nel modello di Širca e Horvat, integrato tra gli anni 1000 e 5000, la variabile atmosferica $p$ parte da 1, raggiunge **4,18888 nell’anno 2314,06** e scende a 2,47426 alla fine dell’intervallo. Sono valori del modello. Il testo assegna al tempo l’unità di anni e lascia senza unità esplicite le altre grandezze. Il picco non va interpretato come una previsione in ppm.

![Emissioni e andamento delle concentrazioni nell’atmosfera e nei due strati oceanici](results/figura_8_20.png)

Il [modello](src/gas_serra/model.py) combina cinque equazioni con un equilibrio algebrico superficiale. Il codice usa la radice con segno meno e segnala le violazioni del dominio reale. Il [confronto numerico](src/gas_serra/solvers.py) affianca RK4 adattivo con dimezzamento del passo, RK45, DOP853 e Radau. Per individuare il picco confrontiamo gli estremi dell’intervallo con i punti stazionari trovati cercando gli zeri di $dp/dt$.

### Fibre muscolari

A parità di parametri, passando da −14 a −13,9 mV, il picco passa da **−5,73 a +24,52 mV** nella variante `sech` e da −13,28 a −13,09 mV nella variante stampata nel libro. Il [confronto delle due cinetiche](results/fibre_estremi.csv) permette di vedere perché la scelta della formula conta.

![Traiettorie e piano di fase per le due varianti del modello di Morris–Lecar](results/figura_8_23.png)

Il [modello di Morris–Lecar](src/gas_serra/morris_lecar.py) include entrambe le versioni. Ponendo $x=(V-V_3)/(2V_4)$, il libro a p. 531 usa $1/(1+\cosh x)$ per il tempo caratteristico di apertura dei canali del potassio. Ermentrout e Rinzel usano $1/\cosh x$. Quest’ultima formula riproduce visivamente la Fig. 8.23. Il notebook copre tutte le sei righe della Tab. 8.1 con [integratori](src/gas_serra/fibre_solvers.py), [esperimenti](src/gas_serra/fibre.py) e [grafici](src/gas_serra/fibre_plots.py) separati.

## Riprodurre il lavoro

Serve Python 3.10 o successivo. Apri un terminale nella radice del progetto e crea l’ambiente virtuale.

**Linux o macOS**

```bash
python3 -m venv .venv
source .venv/bin/activate
```

**Windows PowerShell**

```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
```

**Installazione e controlli su entrambi i sistemi**

```bash
python -m pip install -e .
python -m unittest discover -v
python -m jupyterlab notebooks
```

Apri un notebook ed esegui le celle in ordine. Le tabelle e le figure vengono riscritte in [results/](results/), anche avviando il kernel da `notebooks/`. Per rigenerare solo il tema 2 senza Jupyter esegui `python -m gas_serra.fibre` dalla radice.

- [Test CO₂](test_co2.py) per equilibrio, bilanci, integratori, picco e valore finale.
- [Test fibre](test_fibre.py) per equazioni, Jacobiano, estremi, convergenza e stimoli.

Dopo una modifica al codice del tema 1, confronta il notebook con le slide. Se cambiano metodi, grafici o risultati, aggiorna Canva ed esporta il PDF nello stesso percorso. Il libro, la consegna e la nota personale restano esclusi da Git tramite [.gitignore](.gitignore).

## Fonti e scelte di analisi

- *TEMI D’ESAME AA2627*, p. 1, identifica i due problemi.
- S. Širca e M. Horvat, *Computational Methods in Physics*, 3ª ed., §8.13.3, pp. 526–528 e §8.13.5, pp. 530–532. Fonte di equazioni, parametri, condizioni iniziali, stimoli e quesiti. Il §8.13.3 descrive il sistema come *mildly stiff* e attribuisce la Fig. 8.20 a un RK4 adattivo.
- G. B. Ermentrout e J. Rinzel, [*Analysis of Neural Excitability and Oscillations*](https://personal.math.ubc.ca/~keshet/Bardc7.pdf#page=19), Appendix A, eq. (37), per la variante `sech`.

Le tolleranze, il riferimento Radau ad alta accuratezza, le griglie di ricerca e le finestre di controllo sono scelte numeriche del progetto. L’[indice dei risultati](results/README.md) collega ciascuna verifica ai dati che la documentano.
