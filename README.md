# Quantum Measurement & Decoherence Simulator

Simulator software *lightweight* (Python + NumPy) dezvoltat pentru studiul tranzitiei unda-corpuscul în experimentul cu dubla fanta si al computatiei cuantice bazate pe masuratori (MBQC) pe stari cluster.

## Structura Proiectului
* `src/quantum_core.py` – Operatii fundamentale pe vectori de stare si matrici de densitate (produs tensorial, urma partiala, puritate, fidelitate).
* `src/double_slit.py` – Experimentul 1: Simularea interferentei cu dubla fanta si a decoerentei induse de un detector *which-path*.
* `src/mbqc_cluster.py` – Experimentul 2: Generarea starilor cluster 1D, masuratori adaptive cu zgomot si benchmark-uri (4–10 qubiti).
* `src/literature_benchmarks.py` – Scenarii de validare fata de rezultatele teoretice din literatura (Englert 1996, Raussendorf & Briegel 2003).
* `tests/` – Unit teste automate (`pytest`).

## Instalare si Rulare
```bash
python -m venv venv
.\venv\Scripts\Activate.ps1
pip install -r requirements.txt

# Rulare unit teste
pytest

# Rulare experimente (genereaza CSV-uri si grafice in results/)
python -m src.double_slit
python -m src.mbqc_cluster
python -m src.literature_benchmarks