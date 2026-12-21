"""Parts 2 and 3: simulate allele frequencies under a demes demography,
with several alleles, mutation, migration and selection.

Each generation, for every population, we do these steps in order:
  1. find the parents (same population, or the ancestors for a new population)
  2. pulse migration (one-off events)
  3. continuous migration
  4. introduce new alleles that appear this generation
  5. mutation (an allele takes part in mutation only from its start_time on)
  6. selection
  7. Wright-Fisher sampling of 2N gene copies
"""

from numbers import Integral

import demes
import numpy as np

from . import alleles as al
from .demography import is_alive, load_graph, oldest_event_time, population_size


def mix(p_dest, sources):
    """Mix gene pools. sources is a list of (fraction, frequencies) pairs.

    p' = (1 - sum m_k) p_dest + sum m_k p_k
    """
    total = sum(m for m, _ in sources)
    result = (1 - total) * p_dest
    for m, p in sources:
        result = result + m * p
    return result


def check_alleles(graph, allele_list, start):
    """Check the alleles against the demography. Raises ValueError if they do not fit."""
    names = [d.name for d in graph.demes]
    for a in allele_list:
        where = f"allele {a.name!r}: "
        if a.population is not None and a.population not in names:
            raise ValueError(where + f"population {a.population!r} is not in the demes file "
                                     f"(populations are {names})")
        if a.start_time is None and a.population is not None \
                and not is_alive(graph[a.population], start):
            raise ValueError(where + f"population {a.population!r} does not exist at the start "
                                     f"of the simulation, so the allele cannot be present from "
                                     f"the start; give it a start_time")


def simulate_once(graph, allele_list, rng, burn_in=100):
    """Run the simulation one time. See simulate() for the arguments."""
    al.validate_alleles(allele_list)
    n_alleles = len(allele_list) + 1  # +1 for the wild type
    u = np.array([0.0] + [a.mutation_from_wild_type for a in allele_list])
    v = np.array([0.0] + [a.mutation_to_wild_type for a in allele_list])
    s = np.array([0.0] + [a.selection for a in allele_list])

    # Start far enough in the past to include every event, plus a burn-in.
    allele_times = [a.start_time for a in allele_list if a.start_time is not None]
    start = int(np.ceil(oldest_event_time(graph, allele_times))) + burn_in
    check_alleles(graph, allele_list, start)

    # Generation at time `start`: everyone carries the wild type,
    # except alleles that are "present from the start".
    freqs = {}
    for deme in graph.demes:
        if is_alive(deme, start):
            p = np.zeros(n_alleles)
            present = [(i, a) for i, a in enumerate(allele_list, start=1)
                       if a.start_time is None and a.population in (None, deme.name)]
            total = sum(a.frequency for _, a in present)
            if total > 1 + 1e-9:
                raise ValueError(f"population {deme.name}: the alleles present from the start "
                                 f"have frequencies adding up to {total:.3f} (> 1)")
            for i, a in present:
                p[i] = a.frequency
            p[0] = max(0.0, 1.0 - total)
            freqs[deme.name] = p

    history = {deme.name: {"generation": [], "freq": []} for deme in graph.demes}
    introduced = set()

    def record(t):
        for name, p in freqs.items():
            history[name]["generation"].append(start - t)
            history[name]["freq"].append(p)

    record(start)
    t = start
    while t > 0:
        new_t = t - 1  # we now make the generation that lives at time new_t
        new_freqs = {}

        # An allele takes part in mutation only once it exists (its start_time has
        # been reached); alleles present from the start always take part.
        active = np.array([True] + [a.start_time is None or new_t < a.start_time
                                    for a in allele_list])
        u_now = np.where(active, u, 0.0)
        v_now = np.where(active, v, 0.0)
        for deme in graph.demes:
            if not is_alive(deme, new_t):
                continue

            # 1. Parents
            if deme.name in freqs:
                p = freqs[deme.name]
            else:  # a new population: split from / merge of its ancestors
                p = sum(prop * freqs[anc] for anc, prop in zip(deme.ancestors, deme.proportions))

            # 2. Pulses that happen between t and new_t
            for pulse in graph.pulses:
                if pulse.dest == deme.name and new_t < pulse.time <= t:
                    missing = [src for src in pulse.sources if src not in freqs]
                    if missing:
                        raise ValueError(f"pulse into {deme.name} at time {pulse.time}: "
                                         f"source(s) {missing} do not exist in the "
                                         f"previous generation")
                    p = mix(p, [(prop, freqs[src]) for src, prop in zip(pulse.sources, pulse.proportions)])

            # 3. Continuous migration (rate m = fraction of parents that are migrants)
            incoming = [(m.rate, freqs[m.source]) for m in graph.migrations
                        if m.dest == deme.name and m.start_time > new_t >= m.end_time
                        and m.source in freqs]
            p = mix(p, incoming)

            # 4. New alleles
            for i, a in enumerate(allele_list, start=1):
                if (a.start_time is not None and a.population == deme.name
                        and new_t < a.start_time <= t):
                    p = al.introduce(p, i, a.frequency)
                    introduced.add(i)

            # 5-7. Mutation, selection, sampling
            p = al.mutate(p, u_now, v_now)
            p = al.select(p, s)
            n = population_size(deme, new_t)
            new_freqs[deme.name] = al.sample(p, 2 * n, rng)

        freqs = new_freqs
        t = new_t
        record(t)

    for i, a in enumerate(allele_list, start=1):
        if a.start_time is not None and i not in introduced:
            raise ValueError(f"allele {a.name!r}: population {a.population!r} does not "
                             f"exist at time {a.start_time} generations ago, so the allele "
                             f"cannot be introduced there")

    for name in history:
        history[name]["generation"] = np.array(history[name]["generation"])
        history[name]["freq"] = np.array(history[name]["freq"])
    return history


def simulate(demes_file, allele_list=None, replicates=1, seed=None, burn_in=100):
    """Simulate allele frequencies under the demography in a demes file.

    Parameters
    ----------
    demes_file : path (str or pathlib.Path) to a demes YAML file, or an already
        loaded demes.Graph.
    allele_list : list of Allele objects. Default: one neutral allele "A" at
        frequency 0.5 in every population present at the start.
    replicates : number of independent runs.
    seed : random seed, for reproducible results.
    burn_in : extra generations simulated before the oldest event in the file.

    Returns
    -------
    A dict with
      "alleles":   names of the alleles, the wild type first
      "runs":      one entry per replicate; each is a dict
                   {population name: {"generation": array, "freq": array}}
                   where freq[g, i] is the frequency of allele i in generation g.
    """
    if isinstance(replicates, bool) or not isinstance(replicates, Integral) or replicates < 1:
        raise ValueError("replicates must be a positive integer")
    if isinstance(burn_in, bool) or not isinstance(burn_in, Integral) or burn_in < 0:
        raise ValueError("burn_in must be a non-negative integer")

    if isinstance(demes_file, demes.Graph):
        graph = demes_file.in_generations()
    else:
        graph = load_graph(demes_file)
    if allele_list is None:
        allele_list = [al.Allele(name="A", frequency=0.5)]

    rng = np.random.default_rng(seed)
    runs = [simulate_once(graph, allele_list, rng, burn_in) for _ in range(replicates)]
    return {"alleles": ["wild_type"] + [a.name for a in allele_list], "runs": runs}
