"""Quick checks that the model is physically consistent and matches the benchmark."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bsm1 import asm1, plant  # noqa: E402


def random_state(seed, no_nitrate=False):
    rng = np.random.default_rng(seed)
    C = rng.uniform(0.1, 1, (5, 13)) * [30, 20, 1200, 100, 2500, 150, 450, 3, 10, 10, 2, 6, 5]
    if no_nitrate:
        C[:, asm1.IDX["S_NO"]] = 0.0
    return C


@pytest.mark.parametrize("seed", range(5))
def test_cod_is_conserved(seed):
    """COD in = COD out: oxygen counts as -1, nitrate as -4.57 g COD/g N (no denitrification when S_NO = 0)."""
    R = asm1.reaction_rates(random_state(seed, no_nitrate=True), asm1.PARAMS)
    w = np.zeros(13); w[[0, 1, 2, 3, 4, 5, 6]] = 1; w[7] = -1; w[8] = -4.57
    assert np.allclose(R @ w, 0, atol=1e-8)


@pytest.mark.parametrize("seed", range(5))
def test_nitrogen_is_conserved(seed):
    """Total N is conserved when there is no nitrate (so no N2 gas is formed)."""
    p = asm1.PARAMS
    R = asm1.reaction_rates(random_state(seed, no_nitrate=True), p)
    w = np.zeros(13)
    w[[8, 9, 10, 11]] = 1
    w[[4, 5]] = p["i_XB"]
    w[[2, 6]] = p["i_XP"]
    assert np.allclose(R @ w, 0, atol=1e-8)


def test_temperature_correction_is_identity_at_15C():
    assert asm1.params_at(15.0) == asm1.PARAMS
    assert asm1.params_at(10.0)["mu_A"] < asm1.PARAMS["mu_A"]


def test_steady_state_matches_bsm1():
    """Open-loop steady state vs. published BSM1 values (Alex et al. 2008, Appendix 4)."""
    y = plant.steady_state(plant.Config())
    C, X, S, I = plant.split(y)
    ref_tank5 = dict(S_S=0.88949, X_BH=2559.341, X_BA=149.7963, S_O=0.49094, S_NO=10.4152, S_NH=1.7334)
    for name, ref in ref_tank5.items():
        assert C[4, asm1.IDX[name]] == pytest.approx(ref, rel=2e-3), name
    assert X[0] == pytest.approx(12.4969, rel=2e-3)   # effluent suspended solids
