# Figure e tabelle

Le tabelle riportano simulazioni. I valori completi sono nei CSV con separatore virgola e punto decimale. I notebook rigenerano i file nella stessa cartella.

## Atmosfera e oceano

Per **Eulero esplicito** la colonna `h` indica il passo in anni. Per **RK4 adattivo, RK45 e Radau** si usa `rtol`, con `atol = rtol/100`. I campi non applicabili restano vuoti. Il [grafico del costo](co2_costo.png) riporta lo scarto massimo annuale `max_abs_p`. La colonna `E_fitta` usa 80.001 istanti e include i valori interpolati. La [tabella delle prove](co2_tempi_prove.csv) contiene cinque misure per configurazione.

[Notebook 1](../notebooks/01_problema1_co2.ipynb) · [Figura 8.20](figura_8_20.png)

| Domanda | Tabella | Come leggerla |
| --- | --- | --- |
| Che cosa cambia dal 1000 al 5000? | [Stati iniziale e finale](confronto_iniziale_finale.csv) | Pressione parziale, due concentrazioni e due alcalinità. |
| Quanto costa raggiungere una certa accuratezza? | [Integratori](confronto_integratori.csv) | Confronta gli errori rispetto a Radau con il numero di valutazioni del sistema. |
| Il massimo dipende dalla griglia? | [Picco](convergenza_massimo.csv) | Ogni riga dimezza il passo con cui si cercano i cambi di segno della derivata. |
| L’equilibrio resta definito? | [Dominio](controllo_dominio.csv) | I valori estremi riguardano i 16 001 istanti campionati. |
| Come si controlla il massimo? | [Bilanci](bilanci_co2.csv) · [Riduzione](co2_ridotto.csv) | Verifica con due equazioni. |
| Quanto dura il calcolo? | [Tempi](co2_tempi.csv) | Mediane su cinque prove. |

## Fibre muscolari

[Notebook 2](../notebooks/02_problema2_fibre.ipynb) · Le etichette `testo` e `sech` distinguono le due formule per il tempo caratteristico.

| Esperimento | Grafico | Tabelle |
| --- | --- | --- |
| Quattro stati iniziali e nullcline | [Figura 8.23](figura_8_23.png) | [Estremi](fibre_estremi.csv) |
| Apertura dei canali e accuratezza | [Convergenza](fibre_convergenza.png) | [Errori e costo](fibre_convergenza.csv) |
| Minimi e massimi per 301 correnti | [Regimi e transitori](fibre_correnti.png) | [Scansione](fibre_correnti.csv) e [controlli](fibre_verifiche.csv) |
| Due impulsi e casi di controllo | [Risposta](fibre_impulsi.png) | [Picchi](fibre_impulsi.csv) |

Per la riga 5 della Tab. 8.1, la finestra principale è 400–800 ms. Le colonne con suffisso `_600` usano 600–800 ms e quelle con `_2800` usano 2800–3200 ms per controllare i transitori. Per la riga 6 si confrontano due impulsi con le prove a impulso singolo e a corrente di base costante.
