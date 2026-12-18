# Metodi Computazionali — CO2 atmosferica

Progetto sul problema 1, basato sul §8.13.3, “Influence of Fossil Fuels on Atmospheric CO2 Content”, di Širca e Horvat, *Computational Methods in Physics*.

## Stato

Repository inizializzato. Il modello e il codice numerico verranno aggiunti dopo aver verificato la trascrizione della consegna.

## Esecuzione in locale

Richiede Python 3.10 o successivo. Dalla cartella del repository:

### Linux / macOS

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e .
```

### Windows PowerShell

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e .
```

Per avviare Jupyter: `jupyter lab`.

## Struttura

- `src/gas_serra/`: implementazione Python riutilizzabile.
- `notebooks/`: esplorazione e grafici; il notebook dovrà importare il codice dal pacchetto.
- `results/`: figure e risultati prodotti.

Il PDF del libro e il foglio locale `EsercizioFinale` sono esclusi da Git. Consultare il libro attraverso il proprio accesso e citare la sezione usata nella relazione.
