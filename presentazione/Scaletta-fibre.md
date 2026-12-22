# Eccitazione delle fibre muscolari

[Presentazione in 20 slide](Eccitazione-fibre-muscolari.pdf) · 10 minuti

## 0:00–3:00 · Due partenze quasi identiche

**1 · 0:00–0:20** Quando una fibra muscolare riceve uno stimolo, da cosa dipende la sua risposta? Studiamo il segnale elettrico della membrana. La forza della contrazione è fuori dal modello.

**2 · 0:20–0:45** Indica la scala verticale. Fra le due partenze c’è appena un decimo di millivolt. Lasciamo uguale tutto il resto. Nei primi istanti le curve sembrano quasi parallele. Secondo voi continueranno così?

**3 · 0:45–1:15** Allarghiamo la finestra temporale. Partendo da −14 mV il potenziale resta negativo. Da −13,9 mV sale oltre lo zero. La distanza fra i massimi supera i 30 mV. Per capire il perché dobbiamo guardare dentro la membrana.

**4 · 1:15–1:50** Nel modello, quando aumenta il potenziale, il calcio entra rapidamente e favorisce un’ulteriore salita. Il potassio esce e contrasta questo effetto. La differenza importante è che i canali del potassio impiegano tempo per aprirsi.

**5 · 1:50–2:25** Immaginiamo di fermare la simulazione. Per ripartire dobbiamo conoscere sia il potenziale V sia la frazione w di canali aperti. Anche allo stesso potenziale, la corrente di potassio può cambiare perché dipende da quanti canali sono aperti in quel momento.

**6 · 2:25–3:00** Indica prima il tratteggio arancione e poi il punto verde. A 17 ms il potenziale ha già raggiunto il massimo, ma i canali continuano ad aprirsi per altri 11 ms circa. Questa differenza tra i due tempi aiuta a capire perché il potenziale torna a scendere.

## 3:00–5:05 · Come controlliamo la soluzione

**7 · 3:00–3:30** C’è una difficoltà nel riprodurre la figura del libro. Applicando alla lettera la formula di pagina 531 otteniamo due curve quasi sovrapposte. Prima di attribuire la differenza al metodo numerico abbiamo controllato la fonte citata nel capitolo.

**8 · 3:30–4:05** Ermentrout e Rinzel descrivono una risposta più lenta del potassio. La chiamiamo variante sech dal nome della funzione matematica. A parità di parametri ritroviamo la figura del libro. È un indizio numerico, senza una conferma editoriale di un refuso.

**9 · 4:05–4:40** Per seguire la fibra dividiamo il tempo in piccoli passi e aggiorniamo insieme V e w. Ripetiamo il calcolo dimezzando il passo. Leggi il grafico da sinistra a destra. Il metodo del quarto ordine riduce l’errore più rapidamente. Lo usiamo per confrontare molte correnti.

**10 · 4:40–5:05** Ora togliamo il tempo dall’asse orizzontale. Ogni punto mostra il potenziale e i canali aperti nello stesso istante. Il percorso arancione fa un giro più ampio. Entrambi finiscono vicino al punto scuro.

## 5:05–7:15 · Dall’equilibrio alle oscillazioni

**11 · 5:05–5:35** Applichiamo una corrente costante. Una risposta che oscilla all’inizio può smorzarsi lentamente. Per questo estendiamo la simulazione oltre gli 800 ms della traccia. Usiamo la stessa finestra finale per tutte le correnti.

**12 · 5:35–6:10** Dove i punti sono vicini allo zero, massimo e minimo praticamente coincidono. A correnti intermedie restano distanti. Nella variante sech le oscillazioni iniziano già a 89. Questi limiti valgono per le correnti intere e la partenza provata.

**13 · 6:10–6:45** Scegliamo 90, vicino al margine. La traccia arancione continua a oscillare, la verde rimane quasi ferma. La corrente è identica. Cambiano le condizioni iniziali. Questa coesistenza di due comportamenti stabili prende il nome di bistabilità.

**14 · 6:45–7:15** Immaginate un traguardo sulla linea verticale. Contiamo solo i passaggi in salita. La fibra ripassa nello stesso punto ogni 103 ms circa. Anche dopo una piccola perturbazione torna vicino al suo percorso. È una verifica numerica della stabilità del ritmo.

## 7:15–10:00 · Due impulsi uguali

**15 · 7:15–7:45** Partiamo vicino al riposo nella variante sech. A 100 ms aumentiamo la corrente per appena 5 ms. Anche quando la corrente ritorna a 90, la fibra continua a oscillare. Contiamo sette picchi positivi entro 800 ms.

**16 · 7:45–8:10** Fermati al quarto picco. Chiedi al pubblico che cosa succederà con una seconda spinta identica alla prima. Lascia qualche secondo prima di cambiare slide.

**17 · 8:10–8:40** Segui prima il tratteggio verde. Con un solo impulso ci aspettano altri tre picchi. La linea arancione mostra la prova con due impulsi. Dopo il secondo rimangono piccole oscillazioni che si smorzano.

**18 · 8:40–9:15** Ora spostiamo solo l’istante del secondo impulso. A 465 ms le oscillazioni continuano. A 470, 475 e 480 ms il massimo tardivo resta negativo. A 485 ms ricompaiono i picchi. Abbiamo provato tempi distanti 5 ms, quindi i confini esatti restano aperti.

**19 · 9:15–9:40** In quei cinque millisecondi il potenziale è salito e una parte dei canali si è chiusa. Lo stesso impulso incontra due stati diversi. Alla fine dello stimolo, uno evolve verso il ciclo e l’altro verso il riposo.

**20 · 9:40–10:00** Torna alla domanda iniziale. Per prevedere la risposta serve conoscere lo stato della fibra quando arriva lo stimolo. Nella variante sech lo stesso impulso può sia avviare sia interrompere il ritmo.

## Fonti

- Širca e Horvat, *Computational Methods in Physics*, 3ª ed., §8.13.5, pp. 530–532, Fig. 8.23 e Tab. 8.1.
- Ermentrout e Rinzel, [*Analysis of Neural Excitability and Oscillations*](https://personal.math.ubc.ca/~keshet/Bardc7.pdf#page=19), appendice A, eq. (37).
- [Notebook e verifiche](../notebooks/02_problema2_fibre.ipynb) e [dati numerici](../results/). Le slide 10 e 13–19 seguono la variante sech.
- Illustrazione delle fibre generata con ImageGen. I grafici rappresentano simulazioni.
