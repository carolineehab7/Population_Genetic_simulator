"""A window (graphical user interface) for evosim.

Run it with:   python -m evosim.gui

It uses the same functions as the command line:
  - Part 1 tab:     simulate_wright_fisher()  from wright_fisher.py
  - Parts 2-3 tab:  simulate()  from simulator.py  and  load_alleles()  from alleles.py
Tkinter comes with Python, so nothing extra has to be installed.
"""

import os
import time
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from .alleles import load_alleles
from .simulator import simulate
from .wright_fisher import fixation_generation, outcome, simulate_wright_fisher

# Colours used everywhere in the window and the plots
HEADER = "#1E293B"       # dark blue-grey header bar
BACKGROUND = "#F1F5F9"   # light grey page
CARD = "#FFFFFF"         # white panels
ACCENT = "#4F46E5"       # indigo buttons and highlights
TEXT = "#0F172A"
MUTED = "#64748B"
LINE_COLOURS = ["#4F46E5", "#F97316", "#10B981", "#E11D48", "#0EA5E9",
                "#A855F7", "#EAB308", "#64748B"]
OUTCOME_COLOURS = {"fixed": "#059669", "lost": "#DC2626", "still segregating": "#64748B"}


# ---------------------------------------------------------------------------
# The two simulations. They only compute; they do not touch the window,
# so they are easy to test.
# ---------------------------------------------------------------------------

def run_wright_fisher(N, p0, generations, replicates, seed):
    """Run Part 1. Returns the frequencies and a text summary."""
    freqs = simulate_wright_fisher(N, p0, generations, replicates, seed)
    lines = [f"Wright-Fisher: N={N}, p0={p0}, {generations} generations, seed={seed}"]
    for r, trajectory in enumerate(freqs, start=1):
        when = fixation_generation(trajectory)
        extra = f" (in generation {when})" if when is not None else ""
        lines.append(f"replicate {r}: final frequency {trajectory[-1]:.3f} -> "
                     f"{outcome(trajectory[-1])}{extra}")
    return freqs, "\n".join(lines)


def run_demes(demes_file, alleles_file, replicates, burn_in, seed):
    """Run Parts 2-3. Returns the result of simulate() and a text summary."""
    allele_list = load_alleles(alleles_file) if alleles_file else None
    result = simulate(demes_file, allele_list, replicates, seed, burn_in)
    lines = [f"Demes simulation of {os.path.basename(demes_file)}, seed={seed}"]
    for r, run in enumerate(result["runs"], start=1):
        lines.append(f"replicate {r}:")
        for pop, h in run.items():
            if len(h["generation"]) == 0:
                continue
            final = h["freq"][-1]
            text = ", ".join(f"{name}={f:.3f}" for name, f in zip(result["alleles"][1:], final[1:]))
            lines.append(f"  {pop}: {text}")
    return result, "\n".join(lines)
