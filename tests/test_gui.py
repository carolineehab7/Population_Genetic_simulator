"""Tests for the window (evosim/gui.py). Run with:  pytest

They test the two functions behind the Run buttons, without opening a window.
If Tkinter is not installed, the tests are skipped.
"""
import os

import pytest

pytest.importorskip("tkinter")
from evosim.gui import run_demes, run_wright_fisher  # noqa: E402

EXAMPLES = os.path.join(os.path.dirname(__file__), "..", "examples")


def test_gui_wright_fisher_gives_frequencies_and_summary():
    freqs, summary = run_wright_fisher(N=50, p0=0.3, generations=20, replicates=3, seed=1)
    assert freqs.shape == (3, 21)
    assert "replicate 3" in summary


def test_gui_demes_gives_result_and_summary():
    result, summary = run_demes(os.path.join(EXAMPLES, "split_migration.yaml"),
                                os.path.join(EXAMPLES, "alleles.yaml"),
                                replicates=2, burn_in=100, seed=1)
    assert len(result["runs"]) == 2
    assert "beneficial" in summary
