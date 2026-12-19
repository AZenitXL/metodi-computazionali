# Metodi Computazionali — CO₂ atmosferica e fibre muscolari

- [Tema 1 · CO₂ atmosferica](notebooks/01_problema1_co2.ipynb)
- [Tema 2 · Eccitazione delle fibre muscolari](notebooks/02_problema2_fibre.ipynb)

## Tema 1 — CO₂ atmosferica

Implementazione del problema 1 d’esame, “Influence of Fossil Fuels on Atmospheric CO₂ Content”, §8.13.3 di Simon Širca e Martin Horvat, *Computational Methods in Physics*, 3ª edizione.

### Presentazione del tema 1

[Quando raggiunge il picco la CO₂ in atmosfera?](presentazione/CO2-e-combustibili-fossili.pdf) (PDF) · [Apri in Canva con le note del relatore](https://www.canva.com/d/PPYZP4vBEj4dvzV)

Le 15 slide illustrano in 10 minuti il modello atmosfera–oceano, il confronto degli integratori e la ricerca del massimo della CO₂ atmosferica.

Dopo ogni modifica al codice del tema 1, controllare che le slide siano coerenti con il notebook. Se cambiano metodi, grafici o risultati, aggiornare la presentazione in Canva e sostituire il PDF nello stesso percorso.

## Fonti e ambito

- La consegna `TEMI D’ESAME AA2627.pdf`, p. 1, identifica il tema 1 con il §8.13.3.
- Il modello, i parametri, le condizioni iniziali, la funzione emissiva e i quesiti sono nelle pp. 526–528 del libro.
- Il testo indica il tempo in anni nella figura, ma non assegna unità a `p`, `σ`, `α`, `f` o alle costanti numeriche. I risultati qui prodotti mantengono quindi i valori numerici del modello senza attribuire loro unità o conversioni.

La sezione richiede di integrare da `t=1000` a `t=5000`, riprodurre le curve di concentrazione della Fig. 8.20, confrontare i valori iniziali e finali, individuare il massimo di `p` e discutere la scelta dell’integratore. Il libro descrive il problema come *mildly stiff* e attribuisce la figura a un RK4 adattivo (§8.13.3, pp. 527–528).

## Struttura

- `src/gas_serra/model.py`: parametri, condizioni iniziali, emissioni, equilibrio superficiale e cinque ODE.
- `src/gas_serra/solvers.py`: RK4 adattivo con step doubling, interfaccia a `solve_ivp` e ricerca del massimo su tutto l’intervallo.
- `notebooks/01_problema1_co2.ipynb`: confronto degli integratori, controlli di convergenza/dominio, tabelle e figura.
- `results/`: grafici e tabelle generati dal notebook.

Il ramo con segno meno nella formula di `h_s` segue la relazione stampata nel libro. Il codice non applica clipping al radicando: segnala se il dominio reale della relazione è violato.

## Installazione ed esecuzione

Richiede Python 3.10 o successivo. Dalla cartella del repository:

### Linux / macOS

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e .
jupyter lab notebooks/01_problema1_co2.ipynb
```

### Windows PowerShell

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e .
jupyter lab notebooks/01_problema1_co2.ipynb
```

Eseguire le celle del notebook in ordine per rigenerare grafico e tabelle in `results/`. Le tolleranze, il riferimento Radau ad alta accuratezza e la griglia per la ricerca del massimo sono scelte di analisi del progetto, non requisiti numerici prescritti dal libro.

## Tema 2 — Excitation of Muscle Fibers

La consegna *TEMI D’ESAME AA2627*, p. 1, indica il §8.13.5 di Širca e Horvat, *Computational Methods in Physics*, 3ª ed., pp. 530–532. Il [notebook](notebooks/02_problema2_fibre.ipynb) sviluppa tutte e sei le righe della Tab. 8.1.

**Due formule da distinguere.** A p. 531 si legge `τ_w = 1/(1+cosh(x))`, con `x = (V−V₃)/(2V₄)`. Nella variante `sech` si usa `τ_w = 1/cosh(x)`, come in [Ermentrout e Rinzel, Appendix A, eq. (37)](https://personal.math.ubc.ca/~keshet/Bardc7.pdf#page=19). Solo la seconda riproduce visivamente la Fig. 8.23 e il salto di risposta tra −14 e −13,9 mV. È un riscontro numerico. Entrambe le versioni sono implementate e confrontate a parità di parametri.

Dopo l’installazione descritta sopra, dalla radice del progetto si possono eseguire l’analisi completa, i test e il notebook con i seguenti comandi.

```bash
python -m gas_serra.fibre
python -m unittest -v test_fibre
python -m jupyterlab notebooks/02_problema2_fibre.ipynb
```

Le celle, eseguite in ordine, rigenerano gli stessi risultati del primo comando. Per un ambiente senza interfaccia grafica è sufficiente il primo comando. L’analisi non modifica i risultati della CO₂.

| File in `src/gas_serra/` | Contenuto |
| --- | --- |
| [morris_lecar.py](src/gas_serra/morris_lecar.py) | Equazioni, parametri, stimoli, nullcline, equilibrio e Jacobiano |
| [fibre_solvers.py](src/gas_serra/fibre_solvers.py) | RK2, RK4, riferimento DOP853, ricerca degli estremi e integrazione a tratti |
| [fibre.py](src/gas_serra/fibre.py) | Esperimenti, controlli e generazione delle tabelle |
| [fibre_plots.py](src/gas_serra/fibre_plots.py) | Grafici costruiti dai risultati numerici |

| Domanda | Grafici | Tabelle in `results/` |
| --- | --- | --- |
| Quattro stati iniziali e nullcline | [Fig. 8.23](results/figura_8_23.png) | [Estremi](results/fibre_estremi.csv) |
| Apertura dei canali e accuratezza | [w(t) e convergenza](results/fibre_convergenza.png) | [Errori e costo](results/fibre_convergenza.csv) |
| Minimi e massimi per 301 correnti | [Regimi e transitori](results/fibre_correnti.png) | [Scansione](results/fibre_correnti.csv) e [controlli](results/fibre_verifiche.csv) |
| Due impulsi e casi di controllo | [Risposta](results/fibre_impulsi.png) | [Picchi](results/fibre_impulsi.csv) |

Per la riga 5 la finestra principale è 400–800 ms. Le colonne con suffisso `_600` usano 600–800 ms e quelle con `_2800` usano 2800–3200 ms, un controllo aggiuntivo dei transitori. Le finestre, le tolleranze e le prove senza impulso o con un solo impulso sono scelte di analisi. Il file [test_fibre.py](test_fibre.py) verifica equazioni, Jacobiano, estremi, convergenza e stimoli.

## Materiale del corso

Il PDF del libro, il foglio d’esame e la nota personale locale sono esclusi da Git tramite `.gitignore`; non copiarli nel repository.
