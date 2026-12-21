# tests for wight-fisher simulation

import numpy as np

from evosim import simulate_wright_fisher
from evosim.wright_fisher import outcome

def test_wf_shape_and_start():
    freqs = simulate_wright_fisher(N=50, p0=0.3, generations=20, replicates=4, seed=1)
    assert freqs.shape == (4, 21)
    assert np.all(freqs[:, 0] == 0.3)
    assert np.all((freqs >= 0) & (freqs <= 1))

def test_wf_same_seed_same_result():
    a = simulate_wright_fisher(100, 0.5, 50, 3, seed=7)
    b = simulate_wright_fisher(100, 0.5, 50, 3, seed=7)
    assert np.array_equal(a, b)

def test_wf_fixed_and_lost_alleles_stay():
    assert np.all(simulate_wright_fisher(10, 1.0, 30, seed=1) == 1)
    assert np.all(simulate_wright_fisher(10, 0.0, 30, seed=1) == 0)

def test_wf_small_population_reaches_fixation_or_loss():
    freqs = simulate_wright_fisher(N=5, p0=0.5, generations=500, replicates=20, seed=3)
    assert all(outcome(f) in ("fixed", "lost") for f in freqs[:, -1])

def test_wf_mean_frequency_is_unchanged_by_drift():
    # Under drift alone the expected frequency stays p0.
    freqs = simulate_wright_fisher(N=100, p0=0.3, generations=50, replicates=2000, seed=11)
    assert abs(freqs[:, -1].mean() - 0.3) < 0.03
