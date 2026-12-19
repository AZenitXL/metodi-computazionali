# Metodi Computazionali — CO₂ atmosferica

Implementazione del problema 1 d’esame, “Influence of Fossil Fuels on Atmospheric CO₂ Content”, §8.13.3 di Simon Širca e Martin Horvat, *Computational Methods in Physics*, 3ª edizione.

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

## Materiale del corso

Il PDF del libro, il foglio d’esame e la nota personale locale sono esclusi da Git tramite `.gitignore`; non copiarli nel repository.
