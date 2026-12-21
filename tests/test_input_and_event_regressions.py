"""Regression tests for wrong inputs and event timing."""
from pathlib import Path

import numpy as np
import pytest

from evosim import Allele, simulate

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.mark.parametrize("value", [0, -1, 1.5, True])
def test_invalid_replicates(value):
    with pytest.raises(ValueError, match="replicates must be a positive integer"):
        simulate(EXAMPLES / "constant.yaml", replicates=value)


@pytest.mark.parametrize("value", [-1, 1.5, True])
def test_invalid_burn_in(value):
    with pytest.raises(ValueError, match="burn_in must be a non-negative integer"):
        simulate(EXAMPLES / "constant.yaml", burn_in=value)


def test_exact_first_affected_generation():
    # start = 10 + 5 = 15; boundary t=10; generation 6 records t=9.
    # Using frequency 1 makes the sampling result deterministic.
    x = Allele("late", frequency=1, start_time=10, population="pop")
    run = simulate(EXAMPLES / "constant.yaml", [x], seed=1, burn_in=5)["runs"][0]["pop"]
    assert np.array_equal(run["freq"][:6, 1], np.zeros(6))
    assert run["generation"][6] == 6
    assert run["freq"][6, 1] == 1
