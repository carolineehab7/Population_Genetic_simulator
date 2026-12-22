import math
import os
import sys
import time
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from .alleles import load_alleles
from .simulator import simulate
from .wright_fisher import fixation_generation, outcome, simulate_wright_fisher

BACKGROUND = "#040A13"
CARD = "#0A1526"
BORDER = "#17405C"
ACCENT = "#22D3EE"
HOVER = "#7DE7F7"
SOFT = "#10233A"
TEXT = "#E6F7FF"
MUTED = "#7FA8C6"
LINE_COLOURS = ["#22D3EE", "#FBBF24", "#34D399", "#FB7185", "#60A5FA",
                "#C084FC", "#F97316", "#E2E8F0"]
OUTCOME_COLOURS = {"fixed": "#34D399", "lost": "#FB7185", "still segregating": "#E6F7FF"}
FONT = {"win32": "Segoe UI", "darwin": "Helvetica Neue"}.get(sys.platform, "DejaVu Sans")
MONO = {"win32": "Consolas", "darwin": "Menlo"}.get(sys.platform, "DejaVu Sans Mono")

# wright fisher simulattion
def run_wright_fisher(N, p0, generations, replicates, seed):
    freqs = simulate_wright_fisher(N, p0, generations, replicates, seed)
    lines = [f"Wright-Fisher: N={N}, p0={p0}, {generations} generations, seed={seed}"]
    for r, trajectory in enumerate(freqs, start=1):
        when = fixation_generation(trajectory)
        extra = f" (in generation {when})" if when is not None else ""
        lines.append(f"replicate {r}: final frequency {trajectory[-1]:.3f} -> "
                     f"{outcome(trajectory[-1])}{extra}")
    return freqs, "\n".join(lines)

# demes simulation
def run_demes(demes_file, alleles_file, replicates, burn_in, seed):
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


##### GUI #####
# rounded rectangle shape (used by the buttons)
def rounded_rect(canvas, x1, y1, x2, y2, r, **options):
    r = max(1, min(r, (x2 - x1) / 2, (y2 - y1) / 2))
    points = [x1 + r, y1, x1 + r, y1, x2 - r, y1, x2 - r, y1, x2, y1, x2, y1 + r, x2, y1 + r,
              x2, y2 - r, x2, y2 - r, x2, y2, x2 - r, y2, x2 - r, y2, x1 + r, y2, x1 + r, y2,
              x1, y2, x1, y2 - r, x1, y2 - r, x1, y1 + r, x1, y1 + r, x1, y1]
    return canvas.create_polygon(points, smooth=True, **options)


# button with rounded corners, drawn on a small canvas
class RoundedButton(tk.Canvas):
    def __init__(self, parent, text, command, fill, text_colour, hover, height, font,
                 outline="", radius=10, width=0, bg=CARD):
        super().__init__(parent, height=height, width=width or 1, bg=bg, highlightthickness=0,
                         bd=0, cursor="hand2")
        self.text, self.command, self.font, self.radius = text, command, font, radius
        self.hovering = False
        self.set_colours(fill, text_colour, hover, outline)
        self.bind("<Configure>", lambda e: self.draw())
        self.bind("<Enter>", lambda e: self.set_hover(True))
        self.bind("<Leave>", lambda e: self.set_hover(False))
        self.bind("<ButtonRelease-1>", lambda e: self.command())

    def set_colours(self, fill, text_colour, hover, outline=""):
        self.fill, self.text_colour, self.hover, self.outline = fill, text_colour, hover, outline
        self.draw()

    def set_hover(self, value):
        self.hovering = value
        self.draw()

    def draw(self):
        self.delete("all")
        w, h = self.winfo_width(), int(self["height"])
        if w < 4:
            return
        rounded_rect(self, 1, 1, w - 2, h - 2, self.radius,
                     fill=self.hover if self.hovering else self.fill,
                     outline=self.outline, width=1 if self.outline else 0)
        self.create_text(w / 2, h / 2, text=self.text, fill=self.text_colour, font=self.font)


# slider from 0 to 1 with a rounded track and a round handle
class Slider(tk.Canvas):
    def __init__(self, parent, variable, on_change, height, bg=CARD):
        super().__init__(parent, height=height, width=1, bg=bg, highlightthickness=0, bd=0,
                         cursor="hand2")
        self.variable, self.on_change = variable, on_change
        self.bind("<Configure>", lambda e: self.draw())
        self.bind("<Button-1>", self.move_to)
        self.bind("<B1-Motion>", self.move_to)

    def knob(self):
        return int(self["height"]) // 2 - 2

    def move_to(self, event):
        r = self.knob()
        value = (event.x - r) / max(1, self.winfo_width() - 2 * r)
        value = min(1.0, max(0.0, round(value, 2)))
        self.variable.set(value)
        self.on_change(value)
        self.draw()

    def draw(self):
        self.delete("all")
        w, h, r = self.winfo_width(), int(self["height"]), self.knob()
        if w < 2 * r + 4:
            return
        x = r + 1 + self.variable.get() * (w - 2 * r - 2)
        middle, half = h / 2, max(2, h // 9)
        rounded_rect(self, r, middle - half, w - r, middle + half, half, fill=BORDER, outline="")
        rounded_rect(self, r, middle - half, max(x, r + 2 * half), middle + half, half,
                     fill=ACCENT, outline="")
        self.create_oval(x - r + 2, middle - r + 2, x + r - 2, middle + r - 2,
                         fill=TEXT, outline=ACCENT, width=3)


# Window
class EvosimApp:
    def __init__(self, root):
        self.root = root
        self.scale = max(1.0, root.winfo_fpixels("1i") / 96) 
        root.title("evosim - evolutionary simulator")
        width = min(self.px(1400), root.winfo_screenwidth() - 40)
        height = min(self.px(900), root.winfo_screenheight() - 80)
        root.geometry(f"{width}x{height}")
        root.minsize(min(self.px(980), width), min(self.px(640), height))
        root.configure(bg=BACKGROUND)
        self.setup_style()

        sidebar = tk.Frame(root, bg=CARD)
        sidebar.pack(side="left", fill="y")
        tk.Frame(root, bg=BORDER, width=1).pack(side="left", fill="y")
        main_area = tk.Frame(root, bg=BACKGROUND)
        main_area.pack(side="left", fill="both", expand=True, padx=self.px(18), pady=self.px(14))

        self.build_sidebar(sidebar)
        self.build_results(main_area)

    def px(self, value):
        return round(value * self.scale)

    def setup_style(self):
        px = self.px
        style = ttk.Style()
        style.theme_use("clam")
        style.configure(".", font=(FONT, 10), background=CARD, foreground=TEXT,
                        bordercolor=BORDER, lightcolor=CARD, darkcolor=CARD, troughcolor=SOFT)
        style.configure("Card.TFrame", background=CARD)
        style.configure("Field.TLabel", foreground=MUTED, font=(MONO, 9))
        style.configure("Value.TLabel", foreground=ACCENT, font=(FONT, 11, "bold"))  # slider value

        for name in ("TEntry", "TSpinbox"):
            style.configure(name, padding=px(6), fieldbackground=BACKGROUND, foreground=TEXT,
                            insertcolor=ACCENT, background=SOFT, arrowcolor=ACCENT, arrowsize=px(11))
            style.map(name, bordercolor=[("focus", ACCENT)], lightcolor=[("focus", ACCENT)])

        for name, back, fore, hover in (("TButton", CARD, TEXT, SOFT),
                                        ("Accent.TButton", ACCENT, BACKGROUND, HOVER),
                                        ("Tab.TButton", SOFT, MUTED, BORDER),
                                        ("Active.Tab.TButton", ACCENT, BACKGROUND, ACCENT)):
            edge = BORDER if name == "TButton" else back
            style.configure(name, background=back, foreground=fore, bordercolor=edge,
                            lightcolor=back, darkcolor=back, focuscolor=back,
                            padding=(px(10), px(7)))
            style.map(name, background=[("active", hover)], lightcolor=[("active", hover)],
                      darkcolor=[("active", hover)])
        style.configure("Accent.TButton", font=(MONO, 11, "bold"), padding=(px(10), px(10)))

        style.configure("Vertical.TScrollbar", background=SOFT, troughcolor=CARD, bordercolor=CARD,
                        lightcolor=SOFT, darkcolor=SOFT, arrowcolor=MUTED)
        style.map("Vertical.TScrollbar", background=[("disabled", SOFT), ("active", BORDER)],
                  troughcolor=[("disabled", CARD)], arrowcolor=[("disabled", BORDER)])
        style.configure("Horizontal.TScale", background=ACCENT, troughcolor=BORDER,
                        lightcolor=ACCENT, darkcolor=ACCENT, bordercolor=ACCENT)
        style.configure("Treeview", rowheight=px(28), borderwidth=0, fieldbackground=CARD)
        style.layout("Treeview", [("Treeview.treearea", {"sticky": "nswe"})])
        style.configure("Treeview", background=CARD, foreground=TEXT, font=(MONO, 10))
        style.map("Treeview", background=[("selected", SOFT)], foreground=[("selected", TEXT)])
        style.map("Treeview.Heading", background=[("active", SOFT)])
        style.configure("Treeview.Heading", font=(MONO, 9, "bold"), background=SOFT,
                        foreground=ACCENT, relief="flat", padding=px(6))

    def card(self, parent):
        box = tk.Frame(parent, bg=CARD, highlightbackground=BORDER, highlightcolor=BORDER,
                       highlightthickness=1, padx=self.px(12), pady=self.px(8))
        long, thin, pad_x, pad_y = self.px(14), self.px(2), self.px(12), self.px(8)
        for right in (0, 1):
            for bottom in (0, 1):
                for w, h in ((long, thin), (thin, long)):
                    tk.Frame(box, bg=ACCENT).place(
                        relx=right, rely=bottom, x=pad_x if right else -pad_x, y=pad_y if bottom else -pad_y,
                        width=w, height=h, anchor=("s" if bottom else "n") + ("e" if right else "w"))
        return box

    def label(self, parent, text, size=10, colour=TEXT, bold=False):
        return tk.Label(parent, text=text, bg=parent["bg"], fg=colour, anchor="w", justify="left",
                        font=(FONT, size, "bold" if bold else "normal"))

    # left side: settings 
    def build_sidebar(self, sidebar):
        px = self.px
        inner = tk.Frame(sidebar, bg=CARD)
        inner.pack(fill="both", expand=True, padx=px(18), pady=px(16))
        self.label(inner, "EVOSIM", 22, ACCENT, True).pack(anchor="w")
        self.label(inner, "POPULATION-GENETIC SIMULATOR", 8, MUTED).pack(anchor="w", pady=(0, px(12)))

        switch = tk.Frame(inner, bg=CARD)
        switch.pack(fill="x", pady=(0, px(14)))
        self.pages, self.tab_buttons = [], []
        for i, text in enumerate(("Fixed size", "Demography")):
            button = RoundedButton(switch, text, lambda i=i: self.show_page(i), SOFT, MUTED, BORDER,
                                   px(38), (FONT, 10, "bold"), radius=px(12))
            button.pack(side="left", fill="x", expand=True, padx=(0 if i == 0 else px(6), 0))
            self.tab_buttons.append(button)

        holder = tk.Frame(inner, bg=CARD)
        holder.pack(fill="both", expand=True)
        holder.columnconfigure(0, weight=1)
        holder.rowconfigure(0, weight=1)
        for _ in range(2):
            page = ttk.Frame(holder, style="Card.TFrame")
            page.grid(row=0, column=0, sticky="nsew")
            page.columnconfigure((0, 1), weight=1, uniform="half")
            self.pages.append(page)
        self.wf_fields = self.make_wf_page(self.pages[0])
        self.demes_fields = self.make_demes_page(self.pages[1])
        self.show_page(0)

        RoundedButton(inner, "Save plot...", self.save_plot, CARD, TEXT, SOFT, px(38),
                      (FONT, 10, "bold"), outline=BORDER, radius=px(12)).pack(fill="x")

    def show_page(self, index):
        self.pages[index].tkraise()
        for i, button in enumerate(self.tab_buttons):
            if i == index:
                button.set_colours(ACCENT, BACKGROUND, HOVER)
            else:
                button.set_colours(SOFT, MUTED, BORDER)

    def field_box(self, frame, row, column, label, span=1):
        """A small grey label with room for an input under it."""
        box = ttk.Frame(frame, style="Card.TFrame")
        box.grid(row=row, column=column, columnspan=span, sticky="we",
                 padx=self.px(3), pady=self.px(4))
        ttk.Label(box, text=label, style="Field.TLabel").pack(anchor="w", pady=(0, self.px(2)))
        return box

    def add_field(self, frame, row, column, label, default, low=0, step=1):
        var = tk.StringVar(value=str(default))
        ttk.Spinbox(self.field_box(frame, row, column, label), textvariable=var, from_=low,
                    to=10**9, increment=step, width=9, font=(FONT, 10)).pack(fill="x")
        return var

    def add_slider(self, frame, row, label, default):
        var = tk.DoubleVar(value=default)
        box = self.field_box(frame, row, 0, label, span=2)
        shown = ttk.Label(box, text=f"{default:.2f}", width=5, anchor="e", style="Value.TLabel")
        shown.pack(side="right")
        Slider(box, var, lambda v: shown.configure(text=f"{v:.2f}"), height=self.px(26)).pack(
            side="left", fill="x", expand=True, padx=(0, self.px(8)))
        return var

    def add_file_field(self, frame, row, label, default):
        var = tk.StringVar(value=default)
        box = self.field_box(frame, row, 0, label, span=2)

        def browse():
            path = filedialog.askopenfilename(filetypes=[("YAML files", "*.yaml *.yml"), ("All files", "*.*")])
            if path:
                var.set(path)

        RoundedButton(box, "Browse", browse, SOFT, ACCENT, BORDER, self.px(32), (FONT, 9, "bold"),
                      radius=self.px(10), width=self.px(76)).pack(side="right", padx=(self.px(6), 0))
        ttk.Entry(box, textvariable=var, width=18, font=(FONT, 10)).pack(side="left", fill="x", expand=True)
        return var

    def run_button(self, frame, row, command):
        RoundedButton(frame, "▶   Run simulation", command, ACCENT, BACKGROUND, HOVER, self.px(46),
                      (FONT, 12, "bold"), radius=self.px(14)).grid(
            row=row, column=0, columnspan=2, sticky="we", padx=self.px(3), pady=(self.px(14), 0))

    def make_wf_page(self, frame):
        fields = {
            "N": self.add_field(frame, 0, 0, "Population size N", 100, low=1, step=10),
            "generations": self.add_field(frame, 0, 1, "Generations", 200, low=1, step=50),
            "p0": self.add_slider(frame, 1, "Initial frequency p0", 0.5),
            "replicates": self.add_field(frame, 2, 0, "Replicates", 5, low=1),
            "seed": self.add_field(frame, 2, 1, "Seed (empty = random)", 1),
        }
        self.run_button(frame, 3, self.on_run_wf)
        return fields

    def make_demes_page(self, frame):
        demes = os.path.join("examples", "split_migration.yaml")
        alleles = os.path.join("examples", "alleles.yaml")
        fields = {
            "demes_file": self.add_file_field(frame, 0, "Demes file", demes if os.path.exists(demes) else ""),
            "alleles_file": self.add_file_field(frame, 1, "Alleles file (optional)",
                                                alleles if os.path.exists(alleles) else ""),
            "replicates": self.add_field(frame, 2, 0, "Replicates", 3, low=1),
            "burn_in": self.add_field(frame, 2, 1, "Burn-in generations", 100, step=50),
            "seed": self.add_field(frame, 3, 0, "Seed (empty = random)", 1),
        }
        self.run_button(frame, 4, self.on_run_demes)
        return fields

    # right side: summary, plot and table 
    def build_results(self, area):
        px = self.px
        header = tk.Frame(area, bg=BACKGROUND)
        header.pack(side="top", fill="x", pady=(0, px(10)))
        tk.Label(header, text="ALLELE FREQUENCY ANALYSIS", bg=BACKGROUND, fg=TEXT,
                 font=(MONO, 13, "bold")).pack(side="left", padx=(0, px(16)))
        self.helix = tk.Canvas(header, bg=BACKGROUND, height=px(48), highlightthickness=0)
        self.helix.pack(side="left", fill="x", expand=True)
        self.phase = 0.0
        self.animate_helix()

        cards = tk.Frame(area, bg=BACKGROUND)
        cards.pack(side="top", fill="x")
        self.summary = []
        for i in range(3):
            cards.columnconfigure(i, weight=1, uniform="card")
            box = self.card(cards)
            box.grid(row=0, column=i, sticky="we", padx=(0 if i == 0 else px(10), 0))
            title = self.label(box, "", 9, MUTED)
            title.configure(font=(MONO, 9))
            title.pack(anchor="w")
            value = self.label(box, "", 18, ACCENT, True)
            value.pack(anchor="w")
            self.summary.append((title, value))
        self.show_summary([("Fixed", "-"), ("Lost", "-"), ("Still segregating", "-")])

        self.status = tk.StringVar(value="Ready. Choose your settings and press Run simulation.")
        tk.Label(area, textvariable=self.status, bg=BACKGROUND, fg=MUTED, anchor="w",
                 font=(FONT, 9)).pack(side="bottom", fill="x", pady=(px(8), 0))

        table_card = self.card(area)
        table_card.pack(side="bottom", fill="x")
        self.table = ttk.Treeview(table_card, show="headings", height=5)
        scrollbar = ttk.Scrollbar(table_card, orient="vertical", command=self.table.yview)
        self.table.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side="right", fill="y")
        self.table.pack(side="left", fill="x", expand=True)
        for name, colour in OUTCOME_COLOURS.items():
            self.table.tag_configure(name, foreground=colour)

        plot_card = self.card(area)
        plot_card.pack(side="top", fill="both", expand=True, pady=px(12))
        
        dpi = 100 if sys.platform == "win32" else 100 * self.scale
        self.figure = Figure(figsize=(6, 3), dpi=dpi, facecolor=CARD, edgecolor=CARD, layout="constrained")
        self.canvas = FigureCanvasTkAgg(self.figure, master=plot_card)
        self.canvas.get_tk_widget().configure(highlightthickness=0)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.show_welcome()

    #amimated DNA helix
    def animate_helix(self):
        canvas, px = self.helix, self.px
        canvas.delete("all")
        middle, size = px(24), px(19)
        for k, x in enumerate(range(px(4), canvas.winfo_width() - px(4), px(7))):
            wave = math.sin(x / px(28) + self.phase)
            top, bottom = middle + size * wave, middle - size * wave
            if k % 2 == 0:
                canvas.create_line(x, top, x, bottom, fill=BORDER, width=px(1))
            for y, colour in ((top, ACCENT), (bottom, "#3B82F6")):
                canvas.create_oval(x - px(2), y - px(2), x + px(2), y + px(2), fill=colour, outline="")
        self.phase += 0.08
        self.root.after(60, self.animate_helix)

    def show_summary(self, items):
        for (title, value), (name, number) in zip(self.summary, items):
            title.configure(text=name.upper())
            value.configure(text=str(number))

    #  small helpers 
    @staticmethod
    def read_seed(var):
        text = var.get().strip()
        return int(text) if text else None

    @staticmethod
    def style_axes(ax):
        """Soft, modern look for one plot."""
        ax.set_facecolor(CARD)
        ax.grid(True, color=SOFT, linewidth=0.8)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(BORDER)
        ax.tick_params(colors=MUTED, labelsize=9, length=0)
        ax.set_ylim(-0.02, 1.02)

    def show_welcome(self):
        self.figure.clear()
        ax = self.figure.add_subplot(1, 1, 1)
        ax.axis("off")
        ax.text(0.5, 0.55, "No simulation yet", ha="center", fontsize=14, color=MUTED)
        ax.text(0.5, 0.45, "Press Run simulation to see allele frequencies here.", ha="center", fontsize=10, color=MUTED)
        self.canvas.draw()

    #table for results
    def show_table(self, columns, rows):
        self.table.delete(*self.table.get_children())
        self.table["columns"] = columns
        for col in columns:
            self.table.heading(col, text=col)
            self.table.column(col, width=self.px(110), anchor="center")
        for values, tag in rows:
            self.table.insert("", "end", values=values, tags=(tag,))

    def save_plot(self):
        path = filedialog.asksaveasfilename(defaultextension=".png",
                                            filetypes=[("PNG image", "*.png"), ("PDF", "*.pdf")])
        if path:
            self.figure.savefig(path, dpi=150)
            self.status.set(f"Plot saved to {path}")

    # buttons
    def on_run_wf(self):
        f = self.wf_fields
        start = time.time()
        try:
            freqs, _ = run_wright_fisher(int(f["N"].get()), round(f["p0"].get(), 2),
                                         int(f["generations"].get()), int(f["replicates"].get()),
                                         self.read_seed(f["seed"]))
        except Exception as error:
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
        ax.set_title("Wright-Fisher simulation", color=TEXT, fontsize=11, fontweight="bold", loc="left")
        if len(freqs) <= 10:
            ax.legend(fontsize=8, frameon=False, labelcolor=TEXT, loc="upper left", bbox_to_anchor=(1.0, 1.0))
        self.canvas.draw()

        rows = []
        for r, trajectory in enumerate(freqs, start=1):
            result = outcome(trajectory[-1])
            when = fixation_generation(trajectory)
            rows.append(((r, f"{trajectory[-1]:.3f}", result, "-" if when is None else when), result))
        outcomes = [row[1] for row in rows]
        self.show_summary([(title, outcomes.count(key)) for title, key in
                           (("Fixed", "fixed"), ("Lost", "lost"), ("Still segregating", "still segregating"))])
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

        names = result["alleles"][1:]  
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
        axes[0][0].legend(fontsize=8, frameon=False, labelcolor=TEXT, loc="upper left", bbox_to_anchor=(1.0, 1.0))
        axes[-1][0].set_xlabel("Generation (since start of simulation)", color=MUTED)
        axes[0][0].set_title("Allele frequencies", color=TEXT, fontsize=11, fontweight="bold", loc="left")
        self.canvas.draw()

        rows = []
        for r, run in enumerate(result["runs"], start=1):
            for pop, h in run.items():
                if len(h["generation"]) == 0:
                    continue
                final = h["freq"][-1]
                rows.append(((r, pop, *[f"{x:.3f}" for x in final[1:]]), "still segregating"))
        generations = max(int(h["generation"][-1]) for h in result["runs"][0].values() if len(h["generation"]))
        self.show_summary([("Replicates", len(result["runs"])), ("Populations", len(populations)),
                           ("Generations", generations)])
        self.show_table(["Replicate", "Population", *names], rows)
        self.status.set(f"Done: {len(result['runs'])} replicates of {os.path.basename(f['demes_file'].get())} "
                        f"in {time.time() - start:.2f} s")


def main():
    root = tk.Tk()
    EvosimApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()