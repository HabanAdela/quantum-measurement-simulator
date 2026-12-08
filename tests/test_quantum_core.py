import numpy as np
from src.quantum_core import (
    KET_0, KET_1, KET_PLUS, H, Z,
    state_to_density_matrix, purity, fidelity, partial_trace, tensor_product
)


def test_pure_state_properties():
    rho = state_to_density_matrix(KET_PLUS)
    assert np.isclose(np.trace(rho), 1.0)
    assert np.isclose(purity(rho), 1.0)


def test_maximally_mixed_state():
    rho_mixed = 0.5 * state_to_density_matrix(KET_0) + 0.5 * state_to_density_matrix(KET_1)
    assert np.isclose(np.trace(rho_mixed), 1.0)
    assert np.isclose(purity(rho_mixed), 0.5)


def test_bell_state_partial_trace():
    bell = (tensor_product(KET_0, KET_0) + tensor_product(KET_1, KET_1)) / np.sqrt(2.0)
    rho_bell = state_to_density_matrix(bell)
    rho_reduced = partial_trace(rho_bell, keep_qubits=[0], num_qubits=2)
    
    assert np.isclose(purity(rho_reduced), 0.5)


def test_fidelity_identical():
    rho = state_to_density_matrix(H @ KET_0)
    assert np.isclose(fidelity(rho, rho), 1.0)