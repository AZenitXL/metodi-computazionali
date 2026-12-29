# Metodi Computazionali — CO₂ atmosferica e fibre muscolari

[Presentazione CO₂ · 17 slide](presentazione/CO2-e-combustibili-fossili.pdf) · [Scaletta da 10 minuti](presentazione/Scaletta.md)
[Presentazione fibre muscolari · 20 slide](presentazione/Eccitazione-fibre-muscolari.pdf) · [Scaletta da 10 minuti](presentazione/Scaletta-fibre.md)


- [Tema 1 · CO₂ atmosferica](notebooks/01_problema1_co2.ipynb)
- [Tema 2 · Eccitazione delle fibre muscolari](notebooks/02_problema2_fibre.ipynb)

**Metodi Computazionali · A.A. 2026/27 · Relazione di gruppo**

Yuxuan Alessia Tang · Vitali Giorgia · Minozzi Stefano · Molaro Lorenzo · Maj Riccardo

[Relazione in PDF](Relazione.pdf) · Sintesi dei due temi. I notebook contengono le derivazioni complete e il codice.

La pressione parziale atmosferica della CO₂ raggiunge il massimo intorno all’anno 2314. Per le fibre, la diversa velocità di risposta del potassio cambia l'eccitabilità a parità di nullcline. I notebook contengono le derivazioni, le ipotesi e le verifiche di entrambi i risultati.

## Come riprodurre gli esperimenti

Dalla radice del progetto creare e attivare un ambiente virtuale. Per riprodurre le versioni provate con Python 3.14.4 su Linux usare [requirements-tested.txt](requirements-tested.txt) come file di vincoli. Con altre versioni di Python si può installare direttamente il progetto tramite `python -m pip install -e .`. Le ultime cifre e i passi adattivi possono cambiare con le versioni delle librerie.

**Linux / macOS**

```bash
python3 -m venv .venv
source .venv/bin/activate
```

**Windows PowerShell**

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
```

**Installazione, test e apertura dei due notebook**

```bash
python -m pip install -c requirements-tested.txt -e .
python -m pip check
python -m unittest discover -v
python -m jupyterlab notebooks/01_problema1_co2.ipynb notebooks/02_problema2_fibre.ipynb
```

Selezionare il kernel dell'ambiente appena creato, riavviarlo ed eseguire tutte le celle in ordine per ciascun notebook. Sono supportate la radice del repository e la directory `notebooks/` come cartelle di lavoro. Le tabelle e le figure vengono sovrascritte in `results/`. I test si eseguono in memoria.

## Tema 1 — CO₂ atmosferica

Implementazione del problema 1 d’esame, “Influence of Fossil Fuels on Atmospheric CO₂ Content”, §8.13.3 di Simon Širca e Martin Horvat, *Computational Methods in Physics*, 3ª edizione.

### Fonti e ambito

- La consegna `TEMI D’ESAME AA2627.pdf`, p. 1, identifica il tema 1 con il §8.13.3.
- Il modello, i parametri, le condizioni iniziali, la funzione emissiva e i quesiti sono nelle pp. 526–528 del libro.
- Il testo indica il tempo in anni nella figura, ma non assegna unità a `p`, `σ`, `α`, `f` o alle costanti numeriche. I risultati qui prodotti mantengono quindi i valori numerici del modello senza attribuire loro unità o conversioni.

La sezione richiede di integrare da `t=1000` a `t=5000`, riprodurre i profili di pressione parziale e concentrazione della Fig. 8.20, confrontare i valori iniziali e finali, individuare il massimo di `p` e discutere la scelta dell’integratore. Il libro descrive il problema come *mildly stiff* e attribuisce la figura a un RK4 adattivo (§8.13.3, pp. 527–528).

### Struttura

- `src/gas_serra/model.py`: parametri, condizioni iniziali, emissioni, equilibrio superficiale e cinque ODE.
- `src/gas_serra/solvers.py`: Eulero esplicito, RK4 adattivo con step doubling, interfaccia a `solve_ivp` e ricerca del massimo su tutto l’intervallo.
- `src/gas_serra/diagnostics.py`: residui dei bilanci, soluzione delle alcalinità, modi locali del Jacobiano e massimo della cubica di Hermite.
- `notebooks/01_problema1_co2.ipynb`: confronto degli integratori, controlli di convergenza/dominio, tabelle e figura.
- `results/`: grafici e tabelle generati dal notebook.

Il ramo con segno meno nella formula di `h_s` segue la relazione stampata nel libro. Il codice non applica clipping al radicando: segnala se il dominio reale della relazione è violato.

### Risultati e verifiche

Confrontiamo **Eulero esplicito, RK4 adattivo, RK45 e Radau**. Per Eulero fissiamo il passo a 0,5, 0,25 e 0,125 anni. Per gli altri tre metodi riduciamo la tolleranza relativa da 10⁻⁶ a 10⁻⁸ e poi a 10⁻¹⁰, con tolleranza assoluta cento volte più piccola. RK4 confronta un passo intero con due semipassi e limita il passo intero a un anno. RK45 ad alta precisione controlla il profilo e il picco di Radau anche nella versione a due equazioni.

Nella [slide 11](presentazione/CO2-e-combustibili-fossili.pdf#page=11) riportiamo il massimo scarto assoluto su p nei 4.001 istanti annuali rispetto a Radau con tolleranze 10⁻¹³ e 10⁻¹⁵.

| Metodo | Configurazione | Passi | Scarto massimo su p |
| --- | --- | ---: | ---: |
| RK4 adattivo | rtol = 10⁻⁸ | 4.003 | 1,33 × 10⁻⁷ |
| RK45 | rtol = 10⁻⁸ | 1.599 | 5,05 × 10⁻⁸ |
| Eulero esplicito | h = 0,25 anni | 16.000 | 1,93 × 10⁻³ |
| Radau | rtol = 10⁻⁸ | 344 | 1,33 × 10⁻⁸ |

Dimezzando il passo di Eulero si dimezza anche l’errore, come previsto per il primo ordine. Sulla griglia a intervalli di 0,05 anni nessuno dei tre passi di Eulero raggiunge la soglia di 10⁻⁷. Fra le configurazioni che la raggiungono, Radau ha il [tempo mediano](results/co2_tempi.csv) più breve in questa esecuzione.

Radau fornisce la [figura 8.20](results/figura_8_20.png) e il riferimento per il [confronto degli integratori](results/confronto_integratori.csv). Il picco atmosferico vale circa 4,18887710 nell'anno 2314,05743. Il [raffinamento della ricerca](results/convergenza_massimo.csv) e RK45 ad alta precisione confermano le cifre riportate. Il [confronto fra stati](results/confronto_iniziale_finale.csv) e il [controllo del dominio](results/controllo_dominio.csv) completano l'analisi.

- I [bilanci analitici](results/bilanci_co2.csv) riportano i massimi assoluti dei residui sulla griglia annuale. La sorgente del carbonio viene integrata con la funzione errore. Le alcalinità sono disponibili anche in forma chiusa.
- Lo [studio della stabilità](results/stabilita_rk4.csv) confronta limiti di 1, 2 e 10 anni. Il passo predefinito massimo di un anno contiene l'amplificazione dei modi rapidi nel caso studiato. Il valore 10 serve a riprodurre il problema dello stimatore locale. Le colonne di amplificazione si riferiscono al modo più dissipativo nel passo contenente il peggior errore campionato. I tempi `t_Hermite` e `t_RHS` distinguono il massimo dell'interpolante dallo zero della derivata del modello.
- Il [confronto costo–accuratezza](results/co2_costo.png) usa gli errori effettivi su p e il numero di valutazioni del sistema. Il [dettaglio dei profili](results/co2_compartimenti.png) separa l’oceano dall’atmosfera.
- Il [confronto degli errori](results/confronto_integratori.csv) distingue nodi accettati, griglia annuale e passo 0,05 anni. Le [cinque prove per configurazione](results/co2_tempi_prove.csv) e le [mediane](results/co2_tempi.csv) separano integrazione e valutazione densa. I tempi dipendono dalla macchina e cambiano a ogni esecuzione. Il PDF conserva i risultati della consegna.
- La [verifica ridotta](results/co2_ridotto.csv) integra due ODE e ricostruisce le altre tre componenti dai bilanci. Le cinque colonne con i nomi delle variabili contengono scarti massimi assoluti rispetto a Radau.
- Il [riepilogo spettrale](results/co2_spettro.csv) considera tutti i passi accettati di RK4 per le nove combinazioni di tolleranza e limite del passo. Le [scale temporali](results/co2_scale.png) mostrano i tre modi dissipativi del caso con limite di un anno e tolleranza relativa 10⁻⁶.
- [test_co2.py](test_co2.py) verifica modello, bilanci, ordine osservato, stabilità, ricerca del picco e criteri di arresto.

## Tema 2 — Eccitazione delle fibre muscolari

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
| Due stati a corrente 90 | [Bistabilità](results/fibre_bistabilita.png) | [Correnti](results/fibre_correnti.csv) e [controlli](results/fibre_impulsi.csv) |
| Sezione di Poincaré | [Piano di fase](results/fibre_bistabilita.png) | [Attraversamenti](results/fibre_ritorni.csv) e [derivata della mappa](results/fibre_poincare.csv) |
| Sensibilità al tempo dello stimolo | [Risposta tardiva](results/fibre_fase.png) | [23 tempi del secondo impulso](results/fibre_fase.csv) |

In `fibre_convergenza.csv`, `errore_V_nodi` include tutti i nodi del metodo a passo fisso. Le colonne `delta_picco` e `delta_t_picco` misurano il massimo stimato meno il riferimento DOP853, rispettivamente in mV e ms. La prova di fase usa la variante sech e misura il massimo tra 300 e 600 ms dopo la fine del secondo impulso.

Per la riga 5 la finestra principale è 400–800 ms. Le colonne con suffisso `_600` usano 600–800 ms e quelle con `_2800` usano 2800–3200 ms, un controllo aggiuntivo dei transitori. Il notebook controlla la sensibilità della classificazione alle soglie di 0,5, 1 e 2 mV. Le finestre, le tolleranze e le prove senza impulso o con un solo impulso sono scelte di analisi. Il file [test_fibre.py](test_fibre.py) verifica equazioni, Jacobiano, estremi, convergenza e stimoli.

## Materiale del corso

Il PDF del libro, il foglio d’esame e la nota personale locale sono esclusi da Git tramite `.gitignore`; non copiarli nel repository.
