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

import demes
import numpy as np

from ..Population_Genetic_simulator.evosim import alleles as al
from ..Population_Genetic_simulator.evosim.demography import is_alive, oldest_event_time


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
