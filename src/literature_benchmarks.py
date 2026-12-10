import numpy as np
from src.quantum_core import KET_PLUS, KET_0, Z, H, state_to_density_matrix, fidelity
from src.mbqc_cluster import create_1d_cluster_state, measure_qubit_mbqc
from src.double_slit import simulate_double_slit


def validate_englert_complementarity():
    """
    Valideaza inegalitatea lui Englert (1996) V^2 + D^2 <= 1 pe un set fin de esantioane
    conform metodologiei din Kincaid et al. (2016).
    """
    etas = np.linspace(0.0, 1.0, 11)
    res = simulate_double_slit(list(etas))
    violations = [m for m in res["metrics"] if m["V2_plus_D2"] > 1.02]
    print(f"[Validare Englert / Kincaid] Puncte testate: {len(etas)} | Violari ale limitei teoretice: {len(violations)}")


def validate_raussendorf_briegel_gate():
    """
    Valideaza realizarea unei porti Hadamard prin masuratori pe un cluster state de 2 qubiti,
    conform Raussendorf, Browne & Briegel (2003), Phys. Rev. A 68, 022312.
    Intrare: |+> pe qubitul 0, |+> pe qubitul 1, entanglement CZ.
    Masurare qubit 0 in baza X (unghi 0) -> qubitul 1 trebuie sa fie in starea H|+> = |0>.
    """
    rho_cluster = create_1d_cluster_state(num_qubits=2)
    rho_out, _ = measure_qubit_mbqc(rho_cluster, target=0, num_qubits=2, angle=0.0, error_rate=0.0)
    
    expected_state = H @ KET_PLUS  
    rho_expected = state_to_density_matrix(expected_state)
    fid = fidelity(rho_expected, rho_out)
    print(f"[Validare Raussendorf & Briegel] Fidelitate poarta H pe cluster state: {fid:.6f}")


if __name__ == "__main__":
    validate_englert_complementarity()
    validate_raussendorf_briegel_gate()