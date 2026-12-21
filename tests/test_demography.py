import os
import pathlib

import demes
import numpy as np
import pytest

from evosim import Allele, simulate
from evosim.demography import population_size


EXAMPLES = os.path.join(os.path.dirname(__file__), "..", "examples")


def example(name):
    return os.path.join(EXAMPLES, name)

def test_exponential_growth_sizes():
    graph = demes.load(example("growth.yaml"))
    pop = graph["pop"]
    assert population_size(pop, 500) == 1000      # first, constant epoch
    assert population_size(pop, 199) == round(50 * (2000 / 50) ** (1 / 200))
    assert population_size(pop, 0) == round(50 * (2000 / 50) ** (200 / 200))

def test_demes_reproducible():
    a = simulate(example("split_migration.yaml"), seed=5)
    b = simulate(example("split_migration.yaml"), seed=5)
    for pop in a["runs"][0]:
        assert np.array_equal(a["runs"][0][pop]["freq"], b["runs"][0][pop]["freq"])

def test_split_populations_exist_at_right_times():
    result = simulate(example("split_migration.yaml"), seed=1, burn_in=100)
    run = result["runs"][0]
    # Simulation starts 300 + 100 = 400 generations ago.
    assert run["ancestral"]["generation"][-1] == 100   # ends at the split
    assert run["A"]["generation"][0] == 101            # first generation after the split
    assert run["B"]["generation"][-1] == 400           # lives to the present

def test_merge_takes_average_of_ancestors():
    # Huge populations make drift tiny, so the merged frequency is the average.
    graph = demes.loads("""
time_units: generations
demes:
  - {name: X, epochs: [{start_size: 1000000, end_time: 10}]}
  - {name: Y, epochs: [{start_size: 1000000, end_time: 10}]}
  - {name: M, ancestors: [X, Y], proportions: [0.5, 0.5], start_time: 10,
     epochs: [{start_size: 1000000}]}
""")
    alleles = [Allele("a", frequency=0.8, population="X"), Allele("b", frequency=0.0)]
    run = simulate(graph, alleles, seed=1, burn_in=0)["runs"][0]
    assert abs(run["M"]["freq"][0, 1] - 0.4) < 0.01

def test_pulse_moves_alleles():
    graph = demes.loads("""
time_units: generations
demes:
  - {name: S, epochs: [{start_size: 1000000}]}
  - {name: D, epochs: [{start_size: 1000000}]}
pulses:
  - {sources: [S], dest: D, time: 5, proportions: [0.5]}
""")
    run = simulate(graph, [Allele("a", frequency=1.0, population="S")], seed=1, burn_in=5)["runs"][0]
    assert run["D"]["freq"][0, 1] == 0
    assert abs(run["D"]["freq"][-1, 1] - 0.5) < 0.01

def test_continuous_migration_moves_alleles():
    graph = demes.loads("""
time_units: generations
demes:
  - {name: S, epochs: [{start_size: 1000000}]}
  - {name: D, epochs: [{start_size: 1000000}]}
migrations:
  - {source: S, dest: D, rate: 0.1}
""")
    run = simulate(graph, [Allele("a", frequency=1.0, population="S")], seed=1, burn_in=10)["runs"][0]
    # After 10 generations of 10% migration: 1 - 0.9^10 = 0.651
    assert abs(run["D"]["freq"][-1, 1] - (1 - 0.9 ** 10)) < 0.01

def test_pathlib_path_is_accepted():
    result = simulate(pathlib.Path(example("constant.yaml")), seed=1)
    assert len(result["runs"]) == 1

def test_years_file_is_converted_to_generations():
    run = simulate(example("years.yaml"), seed=1, burn_in=100)["runs"][0]
    # ancestral ends 5000 years / 25 = 200 generations ago; start = 200 + 100 = 300
    assert run["ancestral"]["generation"][-1] == 100
    assert run["africa"]["generation"][-1] == 300

def test_merge_example_runs_and_merged_population_exists_after_merge():
    run = simulate(example("merge.yaml"), seed=1, burn_in=100)["runs"][0]
    assert run["X"]["generation"][-1] == 100 and run["Y"]["generation"][-1] == 100
    assert run["merged"]["generation"][0] == 101
    assert run["merged"]["generation"][-1] == 200

def test_two_alleles_present_from_start_have_the_given_frequencies():
    alleles = [Allele("a", frequency=0.3), Allele("b", frequency=0.2)]
    run = simulate(example("constant.yaml"), alleles, seed=1)["runs"][0]["pop"]
    assert np.allclose(run["freq"][0], [0.5, 0.3, 0.2])

def test_unknown_population_name_gives_error():
    with pytest.raises(ValueError, match="not in the demes file"):
        simulate(example("constant.yaml"), [Allele("x", 0.5, population="TYPO")], seed=1)

def test_population_that_starts_later_cannot_hold_a_start_allele():
    # In split_migration.yaml population A does not exist at the start.
    with pytest.raises(ValueError, match="does not exist at the start"):
        simulate(example("split_migration.yaml"), [Allele("x", 0.5, population="A")], seed=1)


def test_pulse_from_population_that_did_not_exist_yet_gives_clear_error():
    # S starts at 49.8 generations ago, the pulse is at 49.5: S has no
    # previous generation to send migrants from.
    graph = demes.loads("""
time_units: generations
demes:
  - {name: R, epochs: [{start_size: 1000}]}
  - {name: S, ancestors: [R], start_time: 49.8, epochs: [{start_size: 1000}]}
  - {name: D, epochs: [{start_size: 1000}]}
pulses:
  - {sources: [S], dest: D, time: 49.5, proportions: [0.1]}
""")
    with pytest.raises(ValueError, match="do not exist in the previous generation"):
        simulate(graph, seed=1)
