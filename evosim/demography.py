import math
import os

import demes


def load_graph(path):
    # Loads a YAML graph and turns times into generations.
    graph = demes.load(os.fspath(path)) 
    return graph.in_generations()


def is_alive(deme, t):
    # Checks whether the deme exists at this time.
    return deme.start_time > t >= deme.end_time


def population_size(deme, t):
    # Gets the diploid population size at this time.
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
                else:  # Size changes linearly.
                    size = n0 + (n1 - n0) * elapsed / length
            return max(1, round(size))
    raise ValueError(f"deme {deme.name} does not exist at time {t}")


def oldest_event_time(graph, extra_times=()):
    # Finds the oldest finite time in the graph or extra times.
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
