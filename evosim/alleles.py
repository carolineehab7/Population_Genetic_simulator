from dataclasses import dataclass

import numpy as np
import yaml


@dataclass
class Allele:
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
        if unknown:  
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
    seen = set()
    for a in allele_list:
        where = f"allele {a.name!r}: "
        if a.name in seen:
            raise ValueError(where + "allele names must be unique")
        seen.add(a.name)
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

def introduce(p, i, f):
    p = p * (1 - f)
    p[i] += f
    return p


def mutate(p, u, v):
    new = p.copy()
    new[1:] = p[1:] * (1 - v[1:]) + p[0] * u[1:]
    new[0] = p[0] * (1 - u[1:].sum()) + (p[1:] * v[1:]).sum()
    return new


def select(p, s):
    w = 1 + s
    weighted = p * w
    return weighted / weighted.sum()


def sample(p, n_copies, rng):
    """Wright-Fisher sampling of the next generation.

    (k_0, k_1, ...) ~ Multinomial(n_copies, p),  new frequency p_i = k_i / n_copies
    """
    p = np.clip(p, 0, None)
    p = p / p.sum()  
    counts = rng.multinomial(n_copies, p)
    return counts / n_copies
