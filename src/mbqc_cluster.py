import csv
import os
import time
import tracemalloc
import numpy as np
import matplotlib.pyplot as plt
from src.quantum_core import (
    KET_PLUS, KET_0, KET_1, I, X, Z, H, CZ,
    state_to_density_matrix, tensor_product, partial_trace, fidelity, apply_gate_n_qubits
)


def create_1d_cluster_state(num_qubits: int) -> np.ndarray:
    """Genereaza matricea de densitate a unei stari cluster liniare de `num_qubits`."""
    if num_qubits < 2:
        raise ValueError("Sunt necesari cel putin 2 qubiti pentru o stare cluster.")
    
    state = tensor_product(*([KET_PLUS] * num_qubits))
    rho = state_to_density_matrix(state)

    for i in range(num_qubits - 1):
        ops = []
        q = 0
        while q < num_qubits:
            if q == i:
                ops.append(CZ)
                q += 2
            else:
                ops.append(I)
                q += 1
        U_cz = tensor_product(*ops)
        rho = U_cz @ rho @ U_cz.conj().T

    return rho


def measure_qubit_mbqc(rho: np.ndarray, target: int, num_qubits: int, angle: float, error_rate: float = 0.0) -> tuple[np.ndarray, int]:
    """
    Simuleaza o masuratoare proiectiva in baza {|+_alpha>, |-_alpha>} pe qubitul `target`
    cu zgomot stochastic de citire (`error_rate`), urmata de eliminarea qubitului masurat.
    """
    plus_a = (KET_0 + np.exp(1j * angle) * KET_1) / np.sqrt(2.0)
    minus_a = (KET_0 - np.exp(1j * angle) * KET_1) / np.sqrt(2.0)

    P0 = state_to_density_matrix(plus_a)
    P1 = state_to_density_matrix(minus_a)

    ops_0 = [P0 if i == target else I for i in range(num_qubits)]
    M0 = tensor_product(*ops_0)

    ops_1 = [P1 if i == target else I for i in range(num_qubits)]
    M1 = tensor_product(*ops_1)

    prob0 = np.real(np.trace(M0 @ rho))
    rho_m0 = (M0 @ rho @ M0.conj().T) / prob0 if prob0 > 1e-12 else rho

    prob1 = np.real(np.trace(M1 @ rho))
    rho_m1 = (M1 @ rho @ M1.conj().T) / prob1 if prob1 > 1e-12 else rho

    rho_noisy = (1.0 - error_rate) * rho_m0 + error_rate * rho_m1

    remaining = [q for q in range(num_qubits) if q != target]
    rho_reduced = partial_trace(rho_noisy, keep_qubits=remaining, num_qubits=num_qubits)
    return rho_reduced, 0


def run_mbqc_benchmarks(qubit_counts: list[int], error_rates: list[float]) -> list[dict]:
    """
    Masoara timpul de executie, memoria si fidelitatea propagarii informatiei
    pe stari cluster de 4 pana la 10 qubiti.
    """
    benchmark_results = []

    for n in qubit_counts:
        for err in error_rates:
            tracemalloc.start()
            t_start = time.perf_counter()

            rho = create_1d_cluster_state(n)
            current_n = n

            for _ in range(n - 1):
                rho, _ = measure_qubit_mbqc(rho, target=0, num_qubits=current_n, angle=0.0, error_rate=err)
                current_n -= 1

            elapsed_ms = (time.perf_counter() - t_start) * 1000.0
            _, peak_mem_bytes = tracemalloc.get_traced_memory()
            tracemalloc.stop()

            ideal_state = KET_0 if (n - 1) % 2 == 1 else KET_PLUS
            rho_ideal = state_to_density_matrix(ideal_state)
            fid = fidelity(rho_ideal, rho)

            benchmark_results.append({
                "num_qubits": n,
                "error_rate": err,
                "exec_time_ms": round(elapsed_ms, 3),
                "peak_memory_kb": round(peak_mem_bytes / 1024.0, 2),
                "final_fidelity": round(fid, 4)
            })

    return benchmark_results


def export_experiment_2(results: list[dict], output_dir: str = "results"):
    os.makedirs(output_dir, exist_ok=True)
    csv_path = os.path.join(output_dir, "exp2_mbqc_benchmarks.csv")
    with open(csv_path, mode="w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=["num_qubits", "error_rate", "exec_time_ms", "peak_memory_kb", "final_fidelity"])
        writer.writeheader()
        writer.writerows(results)

    no_err = [r for r in results if r["error_rate"] == 0.0]
    qubits = [r["num_qubits"] for r in no_err]
    times = [r["exec_time_ms"] for r in no_err]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
    ax1.plot(qubits, times, marker="o", color="tab:blue", linewidth=2)
    ax1.set_title("Overhead Computational MBQC (4–10 Qubiti)")
    ax1.set_xlabel("Numar de qubiti în starea cluster (N)")
    ax1.set_ylabel("Timp de executie (ms)")
    ax1.grid(True, alpha=0.3)

    for err in sorted(list(set(r["error_rate"] for r in results))):
        sub = [r for r in results if r["error_rate"] == err]
        ax2.plot([r["num_qubits"] for r in sub], [r["final_fidelity"] for r in sub], marker="s", label=f"p_err = {err}")

    ax2.set_title("Fidelitatea Operatiilor MBQC vs. Eroarea de Masurare")
    ax2.set_xlabel("Numar de qubiti (N)")
    ax2.set_ylabel("Fidelitatea starii finale")
    ax2.legend()
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "exp2_mbqc_scaling_fidelity.png"), dpi=150)
    plt.close()


if __name__ == "__main__":
    qubits_list = [4, 5, 6, 7, 8, 9, 10]
    errors_list = [0.0, 0.02, 0.05, 0.10]
    res = run_mbqc_benchmarks(qubits_list, errors_list)
    export_experiment_2(res)
    print("Experimentul 2 finalizat. Rezultate salvate in folderul 'results/'.")
    for r in res:
        if r["error_rate"] in (0.0, 0.05):
            print(r)