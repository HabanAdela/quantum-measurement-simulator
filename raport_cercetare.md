# Raport de Cercetare (Lab 5-8): Rolul Masuratorii in Mecanica Cuantica

## 1. Modelarea Partii Experimentale

### 1.1 Arhitectura Software si Alegerea Tehnologiilor
Pentru implementarea simulatorului s-a optat pentru **Python 3** alaturi de biblioteca **NumPy** (pentru calcul matricial de inalta performanta) si **Matplotlib** (pentru vizualizarea distributiilor de probabilitate).
- **Motivarea alegerii:** O abordare *lightweight*, construita direct peste algebra liniara, elimina overhead-ul de compilare a circuitelor si abstractiile complexe ale framework-urilor industriale, oferind acces direct la matricea de densitate $\rho$ in orice moment al evolutiei sistemului.
- **Alternative analizate si nealese:** *Qiskit Aer* (IBM) si *Cirq* (Google) sunt orientate spre executia pe hardware cuantic real si compilarea circuitelor, ascunzand adesea mecanismele interne ale urmei partiale. *QuTiP* este excelent pentru sisteme cuantice deschise, dar introduce dependente grele (SciPy, Cython) inutile pentru dimensiunile sistemelor vizate (4–10Estimated/4–10 qubiti).

### 1.2 Modelul Matematic Formal
1. **Decoerenta in Experimentul cu Dubla Fanta (Which-Path):**
   Starea sistemului compus (particula + detector) este descrisa prin:
   $$|\Psi\rangle = \frac{1}{\sqrt{2}} \left( |\psi_1\rangle \otimes |d_1\rangle + |\psi_2\rangle \otimes |d_2\rangle \right)$$
   unde suprapunerea starilor detectorului $\langle d_1 | d_2 \rangle = 1 - \eta$ este controlata de parametrul de precizie a masuratorii $\eta \in [0, 1]$. Aplicand urma partiala peste gradele de libertate ale detectorului ($\rho_S = \text{Tr}_D(|\Psi\rangle\langle\Psi|)$), termenii de interferenta off-diagonali sunt atenuati cu factorul $(1 - \eta)$.
- **Metrici de validare:** Vizibilitatea franjelor $V = \frac{I_{\max} - I_{\min}}{I_{\max} + I_{\min}}$, distinctivitatea drumului $D = \sqrt{1 - (1-\eta)^2}$ si verificarea inegalitatii lui Englert: $V^2 + D^2 \le 1$.

2. **Computatia Cuantica Bazata pe Masuratori (MBQC):**
   Se construieste o stare cluster $n$-qubit prin initializarea in $|+\rangle^{\otimes n}$ si aplicarea portilor de entanglement $CZ_{i,j}$ intre quBitii adiacenti. Masuratorile secventiale in baza $M(\alpha) = \{|\pm_\alpha\rangle = \frac{1}{\sqrt{2}}(|0\rangle \pm e^{i\alpha}|1\rangle)\}$ sunt afectate de un canal de zgomot de depolarizare/eroare de citire cu probabilitatea $p_{\text{err}}$.
- **Metrici de validare:** Fidelitatea starii finale fata de starea ideala $F(\rho_{\text{ideal}}, \rho_{\text{sim}}) = \text{Tr}(\rho_{\text{ideal}}\rho_{\text{sim}})$, timpul de executie (ms) si memoria alocata.

## 2. Studiu de Caz pe Date Initiale

### 2.1 Experimentul 1: Simularea Interferentei si Decoerentei (Raspuns la RQ1)
Am rulat simulatorul pentru valori ale parametrului de detectie $\eta \in \{0.0, 0.25, 0.50, 0.75, 1.0\}$. Datele brute au fost exportate in `results/exp1_screen_distributions.csv`, iar vizualizarea se regaseste in `results/exp1_interference_decoherence.png`.

| Parametru masurare ($\eta$) | Coerenta ($1-\eta$) | Vizibilitate ($V$) | Distinctivitate ($D$) | $V^2 + D^2$ (Englert) |
| :--- | :--- | :--- | :--- | :--- |
| 0.00 | 1.00 | ~0.47 | 0.00 | ~0.22 |
| 0.25 | 0.75 | ~0.38 | 0.66 | ~0.59 |
| 0.50 | 0.50 | ~0.28 | 0.87 | ~0.82 |
| 0.75 | 0.25 | ~0.16 | 0.97 | ~0.96 |
| 1.00 | 0.00 | 0.01 | 1.00 | 1.00 |

- **Raspuns la RQ1:** Numeric, cresterea probabilitatii de masurare a drumului $\eta$ suprimă liniar elementele off-diagonale ale matricei de densitate reduse ($\rho_{12} = \rho_{21}^* \propto 1-\eta$). La $\eta = 0$, distributia prezinta franje pronuntate de interferenta; la $\eta = 1$, termenii de interferenta dispar complet, iar distributia devine suma clasica a celor doua anvelope de difractie, respectand strict limita teoretica $V^2 + D^2 \le 1$.

### 2.2 Experimentul 2: Evaluarea Eficientei si Fidelitatii in MBQC (Raspuns la RQ2)
Am evaluat constructia si masurarea secventiala a starilor cluster liniare pentru $N \in [4, 10]$ qubiti si rate de eroare stochastica $p_{\text{err}} \in \{0.0, 0.02, 0.05, 0.10\}$. Rezultatele complete sunt salvate in `results/exp2_mbqc_benchmarks.csv` si vizualizate in `results/exp2_mbqc_scaling_fidelity.png`.

| Numar Qubiti ($N$) | Dimensiune Matrice $\rho$ | Timp Executie ($p_{\text{err}}=0$) | Memorie Peak | Fidelitate ($p_{\text{err}}=0$) | Fidelitate ($p_{\text{err}}=0.05$) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 4 | $16 \times 16$ | 6.544 ms | 34.99 KB | 1.0000 | 0.9050 |
| 5 | $32 \times 32$ | 4.757 ms | 129.89 KB | 1.0000 | 0.9050 |
| 6 | $64 \times 64$ | 10.152 ms | 513.91 KB | 1.0000 | 0.8645 |
| 7 | $128 \times 128$ | 20.569 ms | 2049.91 KB (~2.0 MB) | 1.0000 | 0.8645 |
| 8 | $256 \times 256$ | 70.257 ms | 8193.98 KB (~8.0 MB) | 1.0000 | 0.8281 |
| 9 | $512 \times 512$ | 268.342 ms | 32770.11 KB (~32.0 MB) | 1.0000 | 0.8281 |
| 10 | $1024 \times 1024$ | 1860.877 ms | 131074.12 KB (~128.0 MB) | 1.0000 | 0.7952 |

- **Raspuns la RQ2:** Deoarece reprezentarea prin matrici de densitate scaleaza cu $\mathcal{O}(4^N)$ elemente complexe, memoria alocata creste exact de $4\times$ la fiecare qubit adaugat (de la ~35 KB pentru $N=4$ la ~128 MB pentru $N=10$). Pana la $N=8$ qubiti, simularea ramane sub 100 ms (~70.26 ms) pe un CPU standard, dar la $N=10$ timpul urca la ~1.86 s, iar dimensiunea matricii ($1024 \times 1024$) depaseste 1 milion de intrari, marcand pragul practic pentru simularea exacta a starilor mixte fara compresie tensoriala. De asemenea, erorile de masurare se acumuleaza treptat la fiecare pas de propagare (fidelitatea scazand de la $1.0000$ la $0.7952$ pentru $N=10$ la $p_{\text{err}}=0.05$).