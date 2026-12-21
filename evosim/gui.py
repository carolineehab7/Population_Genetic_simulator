import os
import time
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from .alleles import load_alleles
from .simulator import simulate
from .wright_fisher import fixation_generation, outcome, simulate_wright_fisher

# Colours
HEADER = "#1E293B"       # dark blue-grey header bar
BACKGROUND = "#F1F5F9"   # light grey page
CARD = "#FFFFFF"         # white panels
ACCENT = "#4F46E5"       # indigo buttons and highlights
TEXT = "#0F172A"
MUTED = "#64748B"
LINE_COLOURS = ["#4F46E5", "#F97316", "#10B981", "#E11D48", "#0EA5E9",
                "#A855F7", "#EAB308", "#64748B"]
OUTCOME_COLOURS = {"fixed": "#059669", "lost": "#DC2626", "still segregating": "#64748B"}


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


# ---------------------------------------------------------------------------
# The window
# ---------------------------------------------------------------------------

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

    # ---- look and feel ----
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

    # ---- helpers to build the form ----
    def add_field(self, frame, row, label, default, low=0, high=10**9, step=1):
        """A label and a number box with up/down arrows. Returns its variable."""
        ttk.Label(frame, text=label).grid(row=row, column=0, sticky="w", pady=4, padx=(0, 10))
        var = tk.StringVar(value=str(default))
        ttk.Spinbox(frame, textvariable=var, from_=low, to=high, increment=step,
                    width=10).grid(row=row, column=1, sticky="w", pady=4)
        return var

    def add_slider(self, frame, row, label, default):
        """A label, a slider from 0 to 1 and the value shown next to it."""
        ttk.Label(frame, text=label).grid(row=row, column=0, sticky="w", pady=4, padx=(0, 10))
        var = tk.DoubleVar(value=default)
        box = ttk.Frame(frame, style="Card.TFrame")
        box.grid(row=row, column=1, sticky="w", pady=4)
        shown = ttk.Label(box, text=f"{default:.2f}", width=5)
        ttk.Scale(box, from_=0, to=1, variable=var, length=110,
                  command=lambda v: shown.configure(text=f"{float(v):.2f}")).pack(side="left")
        shown.pack(side="left", padx=(6, 0))
        return var

    def add_file_field(self, frame, row, label, default):
        """A label, a text box for a file path, and a Browse button."""
        ttk.Label(frame, text=label).grid(row=row, column=0, columnspan=2, sticky="w", pady=(8, 2))
        var = tk.StringVar(value=default)
        ttk.Entry(frame, textvariable=var, width=36).grid(row=row + 1, column=0, columnspan=2, sticky="we")

        def browse():
            path = filedialog.askopenfilename(filetypes=[("YAML files", "*.yaml *.yml"), ("All files", "*.*")])
            if path:
                var.set(path)

        ttk.Button(frame, text="Browse...", command=browse).grid(row=row + 2, column=0, sticky="w", pady=(4, 0))
        return var

    def make_wf_tab(self, tabs):
        frame = ttk.Frame(tabs, style="Card.TFrame", padding=12)
        tabs.add(frame, text="Part 1: Wright-Fisher")
        ttk.Label(frame, text="One population of fixed size; only genetic drift acts.",
                  style="Hint.TLabel", wraplength=280).grid(row=0, column=0, columnspan=2, sticky="w", pady=(0, 8))
        fields = {
            "N": self.add_field(frame, 1, "Population size N", 100, low=1, step=10),
            "p0": self.add_slider(frame, 2, "Initial frequency p0", 0.5),
            "generations": self.add_field(frame, 3, "Generations", 200, low=1, step=50),
            "replicates": self.add_field(frame, 4, "Replicates", 5, low=1),
            "seed": self.add_field(frame, 5, "Seed (empty = random)", 1, low=0),
        }
        ttk.Button(frame, text="▶  Run simulation", style="Accent.TButton",
                   command=self.on_run_wf).grid(row=6, column=0, columnspan=2, pady=(16, 6), sticky="we")
        ttk.Button(frame, text="Save plot...", command=self.save_plot).grid(row=7, column=0, columnspan=2, sticky="we")
        return fields

    def make_demes_tab(self, tabs):
        frame = ttk.Frame(tabs, style="Card.TFrame", padding=12)
        tabs.add(frame, text="Parts 2-3: Demes")
        ttk.Label(frame, text="Populations from a demes file; alleles with mutation and selection.",
                  style="Hint.TLabel", wraplength=280).grid(row=0, column=0, columnspan=2, sticky="w")
        demes_default = os.path.join("examples", "split_migration.yaml")
        alleles_default = os.path.join("examples", "alleles.yaml")
        fields = {
            "demes_file": self.add_file_field(frame, 1, "Demes file",
                                              demes_default if os.path.exists(demes_default) else ""),
            "alleles_file": self.add_file_field(frame, 4, "Alleles file (empty = one neutral allele A)",
                                                alleles_default if os.path.exists(alleles_default) else ""),
            "replicates": self.add_field(frame, 7, "Replicates", 3, low=1),
            "burn_in": self.add_field(frame, 8, "Burn-in generations", 100, low=0, step=50),
            "seed": self.add_field(frame, 9, "Seed (empty = random)", 1, low=0),
        }
        ttk.Button(frame, text="▶  Run simulation", style="Accent.TButton",
                   command=self.on_run_demes).grid(row=10, column=0, columnspan=2, pady=(16, 6), sticky="we")
        ttk.Button(frame, text="Save plot...", command=self.save_plot).grid(row=11, column=0, columnspan=2, sticky="we")
        return fields

    # ---- small helpers ----
    @staticmethod
    def read_seed(var):
        text = var.get().strip()
        return int(text) if text else None

    @staticmethod
    def style_axes(ax):
        """Soft, modern look for one plot."""
        ax.set_facecolor(CARD)
        ax.grid(True, color="#E2E8F0", linewidth=0.8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#CBD5E1")
        ax.tick_params(colors=MUTED, labelsize=9)
        ax.set_ylim(-0.02, 1.02)

    def show_welcome(self):
        self.figure.clear()
        ax = self.figure.add_subplot(1, 1, 1)
        ax.axis("off")
        ax.text(0.5, 0.55, "Press  ▶ Run simulation  to start", ha="center", fontsize=15, color=MUTED)
        ax.text(0.5, 0.45, "The allele frequencies will appear here.", ha="center", fontsize=11, color="#94A3B8")
        self.canvas.draw()

    def show_table(self, columns, rows):
        """Fill the results table. rows is a list of (values, tag)."""
        self.table.delete(*self.table.get_children())
        self.table["columns"] = columns
        for col in columns:
            self.table.heading(col, text=col)
            self.table.column(col, width=120, anchor="center")
        for values, tag in rows:
            self.table.insert("", "end", values=values, tags=(tag,))

    def save_plot(self):
        path = filedialog.asksaveasfilename(defaultextension=".png",
                                            filetypes=[("PNG image", "*.png"), ("PDF", "*.pdf")])
        if path:
            self.figure.savefig(path, dpi=150)
            self.status.set(f"Plot saved to {path}")

    # ---- the Run buttons ----
    def on_run_wf(self):
        f = self.wf_fields
        start = time.time()
        try:
            freqs, _ = run_wright_fisher(int(f["N"].get()), round(f["p0"].get(), 2),
                                         int(f["generations"].get()), int(f["replicates"].get()),
                                         self.read_seed(f["seed"]))
        except Exception as error:  # show any problem (bad number, wrong file...) in a pop-up
            messagebox.showerror("evosim", str(error))
            return

        self.figure.clear()
        ax = self.figure.add_subplot(1, 1, 1)
        self.style_axes(ax)
        for r, trajectory in enumerate(freqs, start=1):
            ax.plot(trajectory, linewidth=1.6, color=LINE_COLOURS[(r - 1) % len(LINE_COLOURS)],
                    label=f"replicate {r}")
        ax.set_xlabel("Generation", color=MUTED)
        ax.set_ylabel("Allele frequency", color=MUTED)
        ax.set_title("Wright-Fisher simulation", color=TEXT, fontsize=13, fontweight="bold", loc="left")
        if len(freqs) <= 10:
            ax.legend(fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
        self.figure.tight_layout()
        self.canvas.draw()

        rows = []
        for r, trajectory in enumerate(freqs, start=1):
            result = outcome(trajectory[-1])
            when = fixation_generation(trajectory)
            rows.append(((r, f"{trajectory[-1]:.3f}", result, "-" if when is None else when), result))
        self.show_table(["Replicate", "Final frequency", "Outcome", "Fixed/lost at generation"], rows)
        self.status.set(f"Done: {len(freqs)} replicates, {freqs.shape[1] - 1} generations "
                        f"in {time.time() - start:.2f} s")

    def on_run_demes(self):
        f = self.demes_fields
        start = time.time()
        try:
            result, _ = run_demes(f["demes_file"].get().strip(), f["alleles_file"].get().strip(),
                                  int(f["replicates"].get()), int(f["burn_in"].get()),
                                  self.read_seed(f["seed"]))
        except Exception as error:
            messagebox.showerror("evosim", str(error))
            return

        names = result["alleles"][1:]  # skip the wild type
        populations = list(result["runs"][0].keys())
        self.figure.clear()
        axes = self.figure.subplots(len(names), 1, squeeze=False, sharex=True)
        for i, name in enumerate(names, start=1):
            ax = axes[i - 1][0]
            self.style_axes(ax)
            for k, pop in enumerate(populations):
                for r, run in enumerate(result["runs"]):
                    h = run[pop]
                    if len(h["generation"]) == 0:
                        continue
                    ax.plot(h["generation"], h["freq"][:, i], color=LINE_COLOURS[k % len(LINE_COLOURS)],
                            linewidth=1.3, alpha=0.8, label=pop if r == 0 else None)
            ax.set_ylabel(name, color=MUTED)
        axes[0][0].legend(fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
        axes[-1][0].set_xlabel("Generation (since start of simulation)", color=MUTED)
        axes[0][0].set_title("Allele frequencies", color=TEXT, fontsize=13, fontweight="bold", loc="left")
        self.figure.tight_layout()
        self.canvas.draw()

        rows = []
        for r, run in enumerate(result["runs"], start=1):
            for pop, h in run.items():
                if len(h["generation"]) == 0:
                    continue
                final = h["freq"][-1]
                rows.append(((r, pop, *[f"{x:.3f}" for x in final[1:]]), "still segregating"))
        self.show_table(["Replicate", "Population", *names], rows)
        self.status.set(f"Done: {len(result['runs'])} replicates of {os.path.basename(f['demes_file'].get())} "
                        f"in {time.time() - start:.2f} s")


def main():
    root = tk.Tk()
    EvosimApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()

