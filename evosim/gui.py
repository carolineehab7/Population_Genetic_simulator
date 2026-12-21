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


#### Window ####
class EvosimApp:
    def __init__(self, root):
        self.root = root
        root.title("evosim - evolutionary simulator")
        root.geometry("1200x780")
        root.minsize(1000, 680)
        root.configure(bg=BACKGROUND)
        self.setup_style()

        # Header bar
        header = tk.Frame(root, bg=HEADER, height=64)
        header.pack(fill="x")
        tk.Label(header, text="evosim", bg=HEADER, fg="white",
                 font=("Segoe UI", 20, "bold")).pack(side="left", padx=(20, 10), pady=10)
        tk.Label(header, text="Population-genetic simulator  ·  drift, demography, mutation, selection",
                 bg=HEADER, fg="#CBD5E1", font=("Segoe UI", 11)).pack(side="left", pady=10)

        # Status bar at the bottom
        self.status = tk.StringVar(value="Ready. Choose your settings and press Run.")
        tk.Label(root, textvariable=self.status, bg="#E2E8F0", fg=MUTED, anchor="w",
                 font=("Segoe UI", 9), padx=12, pady=4).pack(side="bottom", fill="x")

        # Left: settings card. Right: plot card and results card.
        body = ttk.Frame(root, style="Page.TFrame", padding=14)
        body.pack(fill="both", expand=True)
        left = ttk.Frame(body, style="Card.TFrame", padding=14)
        left.pack(side="left", fill="y", padx=(0, 14))
        right = ttk.Frame(body, style="Page.TFrame")
        right.pack(side="left", fill="both", expand=True)

        ttk.Label(left, text="Settings", style="Title.TLabel").pack(anchor="w", pady=(0, 8))
        tabs = ttk.Notebook(left)
        tabs.pack(fill="both", expand=True)
        self.wf_fields = self.make_wf_tab(tabs)
        self.demes_fields = self.make_demes_tab(tabs)

        # The results table is packed first (at the bottom) so it always keeps its space
        table_card = ttk.Frame(right, style="Card.TFrame", padding=8)
        table_card.pack(side="bottom", fill="x", pady=(14, 0))
        ttk.Label(table_card, text="Results", style="Title.TLabel").pack(anchor="w", pady=(0, 6))
        self.table = ttk.Treeview(table_card, show="headings", height=6)
        scrollbar = ttk.Scrollbar(table_card, orient="vertical", command=self.table.yview)
        self.table.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side="right", fill="y")
        self.table.pack(side="left", fill="x", expand=True)

        plot_card = ttk.Frame(right, style="Card.TFrame", padding=8)
        plot_card.pack(side="top", fill="both", expand=True)
        self.figure = Figure(figsize=(7, 4), facecolor=CARD)
        self.canvas = FigureCanvasTkAgg(self.figure, master=plot_card)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.show_welcome()
        for name, colour in OUTCOME_COLOURS.items():
            self.table.tag_configure(name, foreground=colour)

    def setup_style(self):
        style = ttk.Style()
        style.theme_use("clam")
        style.configure(".", font=("Segoe UI", 10), background=CARD, foreground=TEXT)
        style.configure("Page.TFrame", background=BACKGROUND)
        style.configure("Card.TFrame", background=CARD)
        style.configure("Title.TLabel", background=CARD, foreground=TEXT, font=("Segoe UI", 13, "bold"))
        style.configure("Hint.TLabel", background=CARD, foreground=MUTED, font=("Segoe UI", 9))
        style.configure("TLabel", background=CARD)
        style.configure("TNotebook", background=CARD, borderwidth=0)
        style.configure("TNotebook.Tab", padding=(12, 6), font=("Segoe UI", 10))
        style.map("TNotebook.Tab", background=[("selected", ACCENT), ("!selected", "#E2E8F0")],
                  foreground=[("selected", "white"), ("!selected", MUTED)])
        style.configure("Accent.TButton", background=ACCENT, foreground="white",
                        font=("Segoe UI", 11, "bold"), padding=(10, 8), borderwidth=0)
        style.map("Accent.TButton", background=[("active", "#4338CA")])
        style.configure("TButton", padding=(8, 5))
        style.configure("Treeview", rowheight=24, font=("Segoe UI", 10))
        style.configure("Treeview.Heading", font=("Segoe UI", 10, "bold"), background="#E2E8F0")
        style.configure("Horizontal.TScale", background=CARD)

    # helpers
    def add_field(self, frame, row, label, default, low=0, high=10**9, step=1):
        """A label and a number box with up/down arrows. Returns its variable."""
        ttk.Label(frame, text=label).grid(row=row, column=0, sticky="w", pady=4, padx=(0, 10))
        var = tk.StringVar(value=str(default))
        ttk.Spinbox(frame, textvariable=var, from_=low, to=high, increment=step,
                    width=10).grid(row=row, column=1, sticky="w", pady=4)
        return var
    #slider
    def add_slider(self, frame, row, label, default):
        ttk.Label(frame, text=label).grid(row=row, column=0, sticky="w", pady=4, padx=(0, 10))
        var = tk.DoubleVar(value=default)
        box = ttk.Frame(frame, style="Card.TFrame")
        box.grid(row=row, column=1, sticky="w", pady=4)
        shown = ttk.Label(box, text=f"{default:.2f}", width=5)
        ttk.Scale(box, from_=0, to=1, variable=var, length=110,
                  command=lambda v: shown.configure(text=f"{float(v):.2f}")).pack(side="left")
        shown.pack(side="left", padx=(6, 0))
        return var

    # file field
    def add_file_field(self, frame, row, label, default):
        ttk.Label(frame, text=label).grid(row=row, column=0, columnspan=2, sticky="w", pady=(8, 2))
        var = tk.StringVar(value=default)
        ttk.Entry(frame, textvariable=var, width=36).grid(row=row + 1, column=0, columnspan=2, sticky="we")

        def browse():
            path = filedialog.askopenfilename(filetypes=[("YAML files", "*.yaml *.yml"), ("All files", "*.*")])
            if path:
                var.set(path)

        ttk.Button(frame, text="Browse...", command=browse).grid(row=row + 2, column=0, sticky="w", pady=(4, 0))
        return var