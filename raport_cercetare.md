# Raport de Cercetare (Lab 5-8): Rolul Măsurătorii în Mecanica Cuantică

## 1. Modelarea Părții Experimentale

### 1.1 Arhitectura Software și Alegerea Tehnologiilor
Pentru implementarea simulatorului s-a optat pentru **Python 3** alături de biblioteca **NumPy** (pentru calcul matricial de înaltă performanță) și **Matplotlib** (pentru vizualizarea distribuțiilor de probabilitate).
* **Motivarea alegerii:** O abordare *lightweight*, construită direct peste algebră liniară, elimină overhead-ul de compilare a circuitelor și abstracțiile complexe ale framework-urilor industriale, oferind acces direct la matricea de densitate $\rho$ în orice moment al evoluției sistemului.
* **Alternative analizate și nealese:** *Qiskit Aer* (IBM) și *Cirq* (Google) sunt orientate spre execuția pe hardware cuantic real și compilarea circuitelor, ascunzând adesea mecanismele interne ale urmei parțiale. *QuTiP* este excelent pentru sisteme cuantice deschise, dar introduce dependențe grele (SciPy, Cython) inutile pentru dimensiunile sistemelor vizate (4–10 qubiți).

### 1.2 Modelul Matematic Formal
1. **Decoerența în Experimentul cu Dubla Fantă (Which-Path):**
   Starea sistemului compus (particulă + detector) este descrisă prin:
   $$|\Psi\rangle = \frac{1}{\sqrt{2}} \left( |\psi_1\rangle \otimes |d_1\rangle + |\psi_2\rangle \otimes |d_2\rangle \right)$$
   unde suprapunerea stărilor detectorului $\langle d_1 | d_2 \rangle = 1 - \eta$ este controlată de parametrul de precizie a măsurătorii $\eta \in [0, 1]$. Aplicând urma parțială peste gradele de libertate ale detectorului ($\rho_S = \text{Tr}_D(|\Psi\rangle\langle\Psi|)$), termenii de interferență off-diagonali sunt atenuați cu factorul $(1 - \eta)$.
   * **Metrici de validare:** Vizibilitatea franjelor $V = \frac{I_{\max} - I_{\min}}{I_{\max} + I_{\min}}$, distinctivitatea drumului $D = \sqrt{1 - (1-\eta)^2}$ și verificarea inegalității lui Englert: $V^2 + D^2 \le 1$.

2. **Computația Cuantică Bazată pe Măsurători (MBQC):**
   Se construiește o stare cluster $n$-qubit prin inițializarea în $|+\rangle^{\otimes n}$ și aplicarea porților de entanglement $CZ_{i,j}$ între qubiții adiacenți. Măsurătorile secvențiale în baza $M(\alpha) = \{|\pm_\alpha\rangle = \frac{1}{\sqrt{2}}(|0\rangle \pm e^{i\alpha}|1\rangle)\}$ sunt afectate de un canal de zgomot de depolarizare/eroare de citire cu probabilitatea $p_{\text{err}}$.
   * **Metrici de validare:** Fidelitatea stării finale față de starea ideală $F(\rho_{\text{ideal}}, \rho_{\text{sim}}) = \text{Tr}(\rho_{\text{ideal}}\rho_{\text{sim}})$, timpul de execuție (ms) și memoria alocată.

## 2. Studiu de Caz pe Date Inițiale

### 2.1 Experimentul 1: Simularea Interferenței și Decoerenței (Răspuns la RQ1)
Am rulat simulatorul pentru valori ale parametrului de detecție $\eta \in \{0.0, 0.25, 0.50, 0.75, 1.0\}$. Datele brute au fost exportate în `results/exp1_screen_distributions.csv`, iar vizualizarea se regăsește în `results/exp1_interference_decoherence.png`.

| Parametru măsurare ($\eta$) | Coerență ($1-\eta$) | Vizibilitate ($V$) | Distinctivitate ($D$) | $V^2 + D^2$ (Englert) |
| :--- | :--- | :--- | :--- | :--- |
| 0.00 | 1.00 | ~0.47 | 0.00 | ~0.22 |
| 0.25 | 0.75 | ~0.38 | 0.66 | ~0.59 |
| 0.50 | 0.50 | ~0.28 | 0.87 | ~0.82 |
| 0.75 | 0.25 | ~0.16 | 0.97 | ~0.96 |
| 1.00 | 0.00 | 0.01 | 1.00 | 1.00 |

* **Răspuns la RQ1:** Numeric, creșterea probabilității de măsurare a drumului $\eta$ suprimă liniar elementele off-diagonale ale matricei de densitate reduse ($\rho_{12} = \rho_{21}^* \propto 1-\eta$). La $\eta = 0$, distribuția prezintă franje pronunțate de interferență; la $\eta = 1$, termenii de interferență dispar complet, iar distribuția devine suma clasică a celor două anvelope de difracție, respectând strict limita teoretică $V^2 + D^2 \le 1$.