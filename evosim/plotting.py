"""Plots of allele frequency over time."""

import matplotlib.pyplot as plt


def plot_wright_fisher(freqs, out=None, title="Wright-Fisher simulation"):
    """One line per replicate. freqs comes from simulate_wright_fisher()."""
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for r, trajectory in enumerate(freqs):
        ax.plot(trajectory, linewidth=1, label=f"replicate {r + 1}")
    ax.set_xlabel("Generation")
    ax.set_ylabel("Allele frequency")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title(title)
    if len(freqs) <= 10:
        ax.legend(fontsize=8)
    _finish(fig, out)


def plot_demes(result, out=None, title="Allele frequencies"):
    """One panel per allele (the wild type is skipped), one colour per population.

    result comes from simulator.simulate().
    """
    names = result["alleles"][1:]
    populations = list(result["runs"][0].keys())
    colours = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    fig, axes = plt.subplots(len(names), 1, figsize=(8, 3.2 * len(names)), squeeze=False)
    for i, name in enumerate(names, start=1):
        ax = axes[i - 1][0]
        for k, pop in enumerate(populations):
            colour = colours[k % len(colours)]
            for r, run in enumerate(result["runs"]):
                h = run[pop]
                if len(h["generation"]) == 0:
                    continue  # this population never existed
                ax.plot(h["generation"], h["freq"][:, i], color=colour, linewidth=1,
                        alpha=0.7, label=pop if r == 0 else None)
        ax.set_ylabel(f"Frequency of {name}")
        ax.set_ylim(-0.02, 1.02)
        ax.legend(fontsize=8)
    axes[-1][0].set_xlabel("Generation (since start of simulation)")
    axes[0][0].set_title(title)
    _finish(fig, out)


def _finish(fig, out):
    fig.tight_layout()
    if out:
        fig.savefig(out, dpi=120)
        print(f"Plot saved to {out}")
    else:
        plt.show()
    plt.close(fig)
