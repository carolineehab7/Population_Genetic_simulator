"""Tests for Part 3 (alleles, mutation, selection, input checks). Run with:  pytest"""

import os

import demes
import numpy as np
import pytest

from evosim import Allele, load_alleles, simulate
from evosim.alleles import introduce, mutate, select


EXAMPLES = os.path.join(os.path.dirname(__file__), "..", "examples")


def example(name):
    return os.path.join(EXAMPLES, name)

def test_introduce():
    p = introduce(np.array([1.0, 0.0]), 1, 0.1)
    assert np.allclose(p, [0.9, 0.1])

def test_mutation_equations():
    p = np.array([0.5, 0.5])
    new = mutate(p, u=np.array([0.0, 0.1]), v=np.array([0.0, 0.2]))
    # p1' = 0.5 * 0.8 + 0.5 * 0.1 = 0.45
    assert np.allclose(new, [0.55, 0.45])
    assert np.isclose(new.sum(), 1)

def test_selection_order():
    p = np.array([0.25, 0.25, 0.25, 0.25])  # wild type, beneficial, neutral, deleterious
    new = select(p, np.array([0.0, 0.1, 0.0, -0.1]))
    assert new[1] > new[2] > new[3]
    assert np.isclose(new.sum(), 1)

def test_selection_beats_neutral_beats_deleterious():
    alleles = [Allele("good", frequency=0.2, selection=0.05),
               Allele("neutral", frequency=0.2),
               Allele("bad", frequency=0.2, selection=-0.05)]
    result = simulate(example("constant.yaml"), alleles, replicates=10, seed=4, burn_in=100)
    final = np.mean([run["pop"]["freq"][-1] for run in result["runs"]], axis=0)
    assert final[1] > final[2] > final[3]

def test_mutation_creates_allele():
    alleles = [Allele("mut", frequency=0.0, mutation_from_wild_type=0.01)]
    run = simulate(example("constant.yaml"), alleles, seed=1, burn_in=100)["runs"][0]
    # Expected after t generations: 1 - (1 - u)^t, about 0.63 for t = 100
    assert run["pop"]["freq"][-1, 1] > 0.4

def test_back_and_forward_mutation_equilibrium():
    # Huge population (no drift): p1 -> u / (u + v)
    graph = demes.loads("""
time_units: generations
demes:
  - {name: big, epochs: [{start_size: 1000000}]}
""")
    alleles = [Allele("m", frequency=0.0, mutation_from_wild_type=0.01,
                      mutation_to_wild_type=0.03)]
    run = simulate(graph, alleles, seed=1, burn_in=500)["runs"][0]["big"]
    assert abs(run["freq"][-1, 1] - 0.01 / 0.04) < 0.01

def test_alleles_file_loads():
    from evosim import load_alleles
    alleles = load_alleles(example("alleles.yaml"))
    assert [a.name for a in alleles] == ["neutral", "beneficial", "deleterious"]
    assert alleles[2].mutation_from_wild_type == 1e-4

def test_example_alleles_file_has_no_early_deleterious_allele():
    alleles = load_alleles(example("alleles.yaml"))
    run = simulate(example("split_migration.yaml"), alleles, seed=1)["runs"][0]
    # deleterious appears 250 generations ago (generation 150); never before that
    anc = run["ancestral"]
    assert np.all(anc["freq"][:, 3] == 0)

@pytest.mark.parametrize("allele", [
    Allele("x", frequency=1.5),
    Allele("x", frequency=float("nan")),
    Allele("x", frequency=0.1, selection=-1.5),
    Allele("x", frequency=0.1, mutation_from_wild_type=2),
    Allele("x", frequency=0.1, mutation_to_wild_type=-0.1),
    Allele("x", frequency=0.1, start_time=0, population="pop"),
    Allele("x", frequency=0.1, start_time=20),          # start_time needs a population
])
def test_bad_allele_values_give_error(allele):
    with pytest.raises(ValueError):
        simulate(example("constant.yaml"), [allele], seed=1)

def test_start_frequencies_adding_above_one_give_error():
    with pytest.raises(ValueError, match="adding up"):
        simulate(example("constant.yaml"), [Allele("a", 0.7), Allele("b", 0.7)], seed=1)

def test_duplicate_allele_names_give_error():
    with pytest.raises(ValueError, match="unique"):
        simulate(example("constant.yaml"), [Allele("a", 0.1), Allele("a", 0.1)], seed=1)

def test_alleles_file_with_typo_in_field_name_gives_error(tmp_path):
    f = tmp_path / "bad.yaml"
    f.write_text("alleles:\n  - name: x\n    selction: 0.1\n")
    with pytest.raises(ValueError, match="unknown field"):
        load_alleles(f)


def test_empty_alleles_file_gives_error(tmp_path):
    f = tmp_path / "empty.yaml"
    f.write_text("alleles: []\n")
    with pytest.raises(ValueError, match="empty"):
        load_alleles(f)
