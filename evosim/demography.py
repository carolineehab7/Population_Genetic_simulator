import math
import os
import demes


def load_graph(path):
    """Load a demes YAML file and convert all times to generations."""
    graph = demes.load(os.fspath(path))  # accepts str and pathlib.Path
    return graph.in_generations()


def is_alive(deme, t):
    """True if the deme exists at time t (generations ago)."""
    return deme.start_time > t >= deme.end_time