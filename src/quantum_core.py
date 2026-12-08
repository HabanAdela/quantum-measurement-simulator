import numpy as np

KET_0 = np.array([[1.0], [0.0]], dtype=complex)
KET_1 = np.array([[0.0], [1.0]], dtype=complex)
KET_PLUS = (KET_0 + KET_1) / np.sqrt(2.0)
KET_MINUS = (KET_0 - KET_1) / np.sqrt(2.0)

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2.0)
CZ = np.diag([1, 1, 1, -1]).astype(complex)


def state_to_density_matrix(psi: np.ndarray) -> np.ndarray:
    """Converteste un vector de stare |psi> in matrice de densitate rho = |psi><psi|."""
    psi = psi.reshape(-1, 1)
    norm = np.linalg.norm(psi)
    if norm == 0:
        raise ValueError("Vectorul de stare nu poate fi nul.")
    psi = psi / norm
    return psi @ psi.conj().T


def tensor_product(*matrices: np.ndarray) -> np.ndarray:
    """Calculeaza produsul tensorial (Kronecker) pentru o lista de matrici/vectori."""
    result = np.array([[1.0]], dtype=complex)
    for mat in matrices:
        result = np.kron(result, mat)
    return result


def purity(rho: np.ndarray) -> float:
    """Calculeaza puritatea unei stari: Tr(rho^2). Este 1 pentru stari pure si < 1 pentru stari mixte."""
    return float(np.real(np.trace(rho @ rho)))


def fidelity(rho1: np.ndarray, rho2: np.ndarray) -> float:
    """Calculeaza fidelitatea intre doua matrici de densitate (pentru cel putin o stare pura: Tr(rho1 * rho2))."""
    return float(np.real(np.trace(rho1 @ rho2)))


def partial_trace(rho: np.ndarray, keep_qubits: list[int], num_qubits: int) -> np.ndarray:
    """Calculeaza urma partiala (partial trace) pastrand doar qubitii din keep_qubits."""
    reshaped = rho.reshape([2] * (2 * num_qubits))
    trace_out = [q for q in range(num_qubits) if q not in keep_qubits]
    
    current_num_qubits = num_qubits
    for q in sorted(trace_out, reverse=True):
        reshaped = np.trace(reshaped, axis1=q, axis2=q + current_num_qubits)
        current_num_qubits -= 1
        
    dim = 2 ** len(keep_qubits)
    return reshaped.reshape((dim, dim))


def apply_gate_n_qubits(rho: np.ndarray, gate: np.ndarray, target: int, num_qubits: int) -> np.ndarray:
    """Aplica o poarta de 1 qubit pe pozitia `target` intr-un sistem de `num_qubits`."""
    ops = [gate if i == target else I for i in range(num_qubits)]
    U = tensor_product(*ops)
    return U @ rho @ U.conj().T