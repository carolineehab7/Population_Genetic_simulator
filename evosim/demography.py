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


def population_size(deme, t):
    """Number of diploid individuals in the deme at time t.

    Inside an epoch that runs from time t0 (start) to t1 (end):
      constant:     N(t) = N0
      exponential:  N(t) = N0 * exp(r * (t0 - t)),  r = ln(N1 / N0) / (t0 - t1)
      linear:       N(t) = N0 + (N1 - N0) * (t0 - t) / (t0 - t1)
    N0 = start_size, N1 = end_size. The result is rounded to a whole number.
    """
    for epoch in deme.epochs:
        if epoch.start_time > t >= epoch.end_time:
            n0, n1 = epoch.start_size, epoch.end_size
            if epoch.size_function == "constant" or math.isinf(epoch.start_time):
                size = n0
            else:
                length = epoch.start_time - epoch.end_time
                elapsed = epoch.start_time - t
                if epoch.size_function == "exponential":
                    r = math.log(n1 / n0) / length
                    size = n0 * math.exp(r * elapsed)
                else:  # linear
                    size = n0 + (n1 - n0) * elapsed / length
            return max(1, round(size))
    raise ValueError(f"deme {deme.name} does not exist at time {t}")


def oldest_event_time(graph, extra_times=()):
    """The oldest finite time mentioned in the graph (or in extra_times)."""
    times = [0.0]
    for deme in graph.demes:
        times.append(deme.start_time)
        times.append(deme.end_time)
        for epoch in deme.epochs:
            times.append(epoch.end_time)
    for m in graph.migrations:
        times += [m.start_time, m.end_time]
    for pulse in graph.pulses:
        times.append(pulse.time)
    times += list(extra_times)
    return max(t for t in times if not math.isinf(t))
