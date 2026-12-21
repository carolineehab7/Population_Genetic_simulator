"""Tests for the generation loop, the command line and plotting. Run with:  pytest"""

import os
import subprocess
import sys

import numpy as np
import pytest

from evosim import Allele, simulate
from evosim.cli import main


EXAMPLES = os.path.join(os.path.dirname(__file__), "..", "examples")


def example(name):
    return os.path.join(EXAMPLES, name)

def test_allele_appears_at_start_time_in_right_population():
    alleles = [Allele("new", frequency=0.1, start_time=50, population="A")]
    run = simulate(example("split_migration.yaml"), alleles, seed=2, burn_in=100)["runs"][0]
    gens = run["A"]["generation"]
    freq = run["A"]["freq"][:, 1]
    # start = 400 generations ago, so 50 generations ago is generation 350
    assert np.all(freq[gens < 350] == 0)
    assert np.all(run["ancestral"]["freq"][:, 1] == 0)

def test_allele_in_missing_population_gives_error():
    alleles = [Allele("bad", frequency=0.1, start_time=350, population="A")]
    with pytest.raises(ValueError):
        simulate(example("split_migration.yaml"), alleles, seed=1)

def test_mutation_waits_for_allele_start_time():
    # Mutation into an allele must not create it before its start_time.
    alleles = [Allele("late", frequency=0.0, start_time=50, population="pop",
                      mutation_from_wild_type=0.05)]
    run = simulate(example("constant.yaml"), alleles, seed=1, burn_in=100)["runs"][0]["pop"]
    gens, freq = run["generation"], run["freq"][:, 1]
    # start = 100, so 50 generations ago is generation 50
    assert np.all(freq[gens < 50] == 0)
    assert freq[-1] > 0            # ...but mutation does create it afterwards

def test_cli_wf_prints_outcome_and_is_reproducible(capsys):
    main(["wf", "--N", "10", "--generations", "100", "--replicates", "3",
          "--seed", "2", "--no-plot"])
    first = capsys.readouterr().out
    main(["wf", "--N", "10", "--generations", "100", "--replicates", "3",
          "--seed", "2", "--no-plot"])
    assert first == capsys.readouterr().out
    assert "replicate 3" in first and ("fixed" in first or "lost" in first)

def test_cli_demes_with_alleles_file(capsys):
    main(["demes", example("split_migration.yaml"), "--alleles", example("alleles.yaml"),
          "--seed", "1", "--no-plot"])
    out = capsys.readouterr().out
    assert "beneficial=" in out and "deleterious=" in out

def test_python_dash_m_evosim_works():
    done = subprocess.run([sys.executable, "-m", "evosim", "wf", "--no-plot", "--seed", "1",
                           "--generations", "5", "--replicates", "1"],
                          capture_output=True, text=True)
    assert done.returncode == 0 and "replicate 1" in done.stdout


def test_cli_says_never_present_for_alleles_that_never_appeared(capsys):
    # The ancestral population ends before "beneficial" appears.
    main(["demes", example("split_migration.yaml"), "--alleles", example("alleles.yaml"),
          "--seed", "1", "--no-plot"])
    out = capsys.readouterr().out
    ancestral_line = [line for line in out.splitlines() if "ancestral" in line][0]
    assert "beneficial=0.000 (never present)" in ancestral_line


def test_cli_saves_plot(tmp_path, monkeypatch):
    monkeypatch.setenv("MPLBACKEND", "Agg")
    out = tmp_path / "wf.png"
    main(["wf", "--generations", "20", "--seed", "1", "--out", str(out)])
    assert out.exists() and out.stat().st_size > 0
