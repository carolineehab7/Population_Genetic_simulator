"""Description of the alleles in the simulation, and the maths that acts on them.

Allele number 0 is always the wild type. The alleles the user adds are
numbered 1, 2, 3, ... in the order they are given.
"""

from dataclasses import dataclass

import numpy as np
import yaml


@dataclass
class Allele:
    """One allele added by the user.

    name : a label, for example "A".
    frequency : its frequency when it appears.
    start_time : when it appears, in generations ago (same clock as the demes
        file). None means "present from the very start of the simulation".
        Mutation to/from this allele is also switched on only from this time.
    population : the population (deme) it appears in. None means "every
        population that exists at the start" (only allowed when start_time is None).
    selection : selection coefficient s. s > 0 beneficial, s = 0 neutral,
        s < 0 deleterious. Fitness of the allele is 1 + s (wild type has 1).
    mutation_from_wild_type : rate u at which wild type copies mutate into this allele.
    mutation_to_wild_type : rate v at which copies of this allele mutate back to wild type.
    """

    name: str
    frequency: float = 0.0
    start_time: float = None
    population: str = None
    selection: float = 0.0
    mutation_from_wild_type: float = 0.0
    mutation_to_wild_type: float = 0.0


FIELDS = {"name", "frequency", "start_time", "population", "selection",
          "mutation_from_wild_type", "mutation_to_wild_type"}


def load_alleles(path):
    """Read a list of alleles from a YAML file (see examples/alleles.yaml)."""
    with open(path) as f:
        data = yaml.safe_load(f)
    if not isinstance(data, dict) or not isinstance(data.get("alleles"), list):
        raise ValueError(f"{path}: expected a top-level list called 'alleles'")
    if not data["alleles"]:
        raise ValueError(f"{path}: the 'alleles' list is empty; add at least one allele")

    alleles = []
    for entry in data["alleles"]:
        if "name" not in entry:
            raise ValueError(f"{path}: every allele needs a 'name'")
        unknown = set(entry) - FIELDS
        if unknown:  # catches typos such as "selction"
            raise ValueError(f"{path}: allele {entry['name']!r} has unknown field(s) "
                             f"{sorted(unknown)}; allowed fields: {sorted(FIELDS)}")
        start = entry.get("start_time")
        alleles.append(Allele(
            name=str(entry["name"]),
            frequency=float(entry.get("frequency", 0.0)),
            start_time=None if start is None else float(start),
            population=entry.get("population"),
            selection=float(entry.get("selection", 0.0)),
            # float() also turns text like "1e-5" into a number
            mutation_from_wild_type=float(entry.get("mutation_from_wild_type", 0.0)),
            mutation_to_wild_type=float(entry.get("mutation_to_wild_type", 0.0)),
        ))
    validate_alleles(alleles)
    return alleles


def validate_alleles(allele_list):
    """Check the numbers in a list of Allele objects. Raises ValueError if wrong.

    (Checks that need the demes graph, such as "does this population exist?",
    are done in simulator.check_alleles.)
    """
    seen = set()
    for a in allele_list:
        where = f"allele {a.name!r}: "
        if a.name in seen:
            raise ValueError(where + "allele names must be unique")
        seen.add(a.name)
        # "not (0 <= x <= 1)" is also True for NaN, so NaN is rejected too
        if not 0 <= a.frequency <= 1:
            raise ValueError(where + f"frequency must be between 0 and 1, got {a.frequency}")
        if not a.selection > -1:
            raise ValueError(where + f"selection must be greater than -1 (fitness 1+s "
                                     f"must be positive), got {a.selection}")
        for label, rate in (("mutation_from_wild_type", a.mutation_from_wild_type),
                            ("mutation_to_wild_type", a.mutation_to_wild_type)):
            if not 0 <= rate <= 1:
                raise ValueError(where + f"{label} must be between 0 and 1, got {rate}")
        if a.start_time is not None:
            if not a.start_time > 0:
                raise ValueError(where + f"start_time must be greater than 0 generations ago "
                                         f"(0 is the present), got {a.start_time}")
            if a.population is None:
                raise ValueError(where + "start_time needs a population "
                                         "(the population where the allele appears)")
    total_u = sum(a.mutation_from_wild_type for a in allele_list)
    if total_u > 1:
        raise ValueError(f"mutation_from_wild_type rates add up to {total_u} (> 1)")


# ---------------------------------------------------------------------------
# The equations. p is a numpy array of allele frequencies, p[0] = wild type.
# ---------------------------------------------------------------------------

def introduce(p, i, f):
    """Allele i appears with frequency f. All other alleles shrink to make room.

    p'_j = p_j (1 - f)   for j != i
    p'_i = p_i (1 - f) + f
    """
    p = p * (1 - f)
    p[i] += f
    return p


def mutate(p, u, v):
    """Mutation between the wild type (0) and every other allele i.

    u[i] = rate wild type -> allele i, v[i] = rate allele i -> wild type.
    p'_i = p_i (1 - v_i) + p_0 u_i            (i = 1, 2, ...)
    p'_0 = p_0 (1 - sum u_i) + sum p_i v_i
    """
    new = p.copy()
    new[1:] = p[1:] * (1 - v[1:]) + p[0] * u[1:]
    new[0] = p[0] * (1 - u[1:].sum()) + (p[1:] * v[1:]).sum()
    return new


def select(p, s):
    """Selection. Allele i has fitness w_i = 1 + s_i.

    p'_i = p_i w_i / sum_j (p_j w_j)
    """
    w = 1 + s
    weighted = p * w
    return weighted / weighted.sum()


def sample(p, n_copies, rng):
    """Wright-Fisher sampling of the next generation.

    (k_0, k_1, ...) ~ Multinomial(n_copies, p),  new frequency p_i = k_i / n_copies
    """
    p = np.clip(p, 0, None)
    p = p / p.sum()  # remove tiny rounding errors
    counts = rng.multinomial(n_copies, p)
    return counts / n_copies
