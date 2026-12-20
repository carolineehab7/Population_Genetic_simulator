"""Command line interface. Run `evosim --help` to see the options."""

import argparse

from .alleles import load_alleles
from .simulator import simulate
from .wright_fisher import fixation_generation, outcome, simulate_wright_fisher


def run_wf(args):
    freqs = simulate_wright_fisher(args.N, args.p0, args.generations, args.replicates, args.seed)
    print(f"Wright-Fisher: N={args.N}, p0={args.p0}, {args.generations} generations, seed={args.seed}")
    for r, trajectory in enumerate(freqs, start=1):
        result = outcome(trajectory[-1])
        when = fixation_generation(trajectory)
        extra = f" (in generation {when})" if when is not None else ""
        print(f"  replicate {r}: final frequency {trajectory[-1]:.3f} -> {result}{extra}")
    if not args.no_plot:
        from .plotting import plot_wright_fisher
        plot_wright_fisher(freqs, args.out)


def run_demes(args):
    allele_list = load_alleles(args.alleles) if args.alleles else None
    result = simulate(args.demes_file, allele_list, args.replicates, args.seed, args.burn_in)
    print(f"Demes simulation of {args.demes_file}, seed={args.seed}")
    for r, run in enumerate(result["runs"], start=1):
        print(f"  replicate {r}:")
        for pop, h in run.items():
            if len(h["generation"]) == 0:
                continue
            final = h["freq"][-1]
            gen = h["generation"][-1]
            # highest frequency each allele ever reached in this population
            ever = h["freq"][:, 1:].max(axis=0)
            text = ", ".join(
                f"{name}={f:.3f} ({outcome(f) if seen > 0 else 'never present'})"
                for name, f, seen in zip(result["alleles"][1:], final[1:], ever))
            print(f"    {pop} (last generation {gen}): {text}")
    if not args.no_plot:
        from .plotting import plot_demes
        plot_demes(result, args.out, title=f"Allele frequencies: {args.demes_file}")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="evosim", description="Evolutionary simulator")
    sub = parser.add_subparsers(dest="command", required=True)

    wf = sub.add_parser("wf", help="single population of fixed size (Wright-Fisher)")
    wf.add_argument("--N", type=int, default=100, help="population size (diploid individuals)")
    wf.add_argument("--p0", type=float, default=0.5, help="initial allele frequency")
    wf.add_argument("--generations", type=int, default=200, help="number of generations")
    wf.add_argument("--replicates", type=int, default=5, help="number of replicates")
    wf.set_defaults(func=run_wf)

    dm = sub.add_parser("demes", help="simulate a demography from a demes file")
    dm.add_argument("demes_file", help="path to a demes YAML file")
    dm.add_argument("--alleles", help="YAML file describing the alleles (optional)")
    dm.add_argument("--replicates", type=int, default=1, help="number of replicates")
    dm.add_argument("--burn-in", type=int, default=100,
                    help="generations simulated before the oldest event in the file")
    dm.set_defaults(func=run_demes)

    for p in (wf, dm):
        p.add_argument("--seed", type=int, default=None, help="random seed (for reproducibility)")
        p.add_argument("--out", help="save the plot to this file instead of showing it")
        p.add_argument("--no-plot", action="store_true", help="do not plot, only print results")

    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
