
"""
PERSON 2 - Demography: read a demes file and answer "what exists at time t?".

Time convention (same as the demes format): times are "generations AGO".
Larger number = further in the past, 0 = the present.
A population (deme) exists for  end_time <= t < start_time.
The simulator starts at time t = G (the oldest time) and runs forward to t = 0.

Main entry points:
  load_demography(path, generations=None) -> Demography
  Demography.alive(t)          populations that exist at time t
  Demography.size(name, t)     population size at time t (constant / exponential epochs)
  Demography.ancestors(name)   [(ancestor, proportion), ...] for splits and merges
  Demography.migrations_at(t)  continuous migration  [(source, dest, rate), ...]
  Demography.pulses_at(t)      one-off pulses at exactly time t
"""

import math
import warnings

import demes

DEFAULT_GENERATIONS = 100          # used when the file has no finite time at all


def _t(x):
    """Time from the file -> whole number of generations (infinity stays infinity)."""
    return x if math.isinf(x) else int(round(x))


def load_demography(path, generations=None):
    """Read a demes YAML file (any time unit) and return a Demography."""
    graph = demes.load(path).in_generations()
    return Demography(graph, generations)


class Demography:
    def __init__(self, graph, generations=None):
        self.graph = graph
        self.names = [deme.name for deme in graph.demes]
        self.deme = {deme.name: deme for deme in graph.demes}

        oldest = self._oldest_finite_time()
        if generations is None:
            generations = oldest if oldest > 0 else DEFAULT_GENERATIONS
        if generations < oldest:
            raise ValueError(
                f"generations ({generations}) is smaller than the oldest event in "
                f"the demes file ({oldest}); use at least {oldest}")
        if generations < 1:
            raise ValueError("generations must be at least 1")
        self.generations = int(generations)       # G: the simulation starts at t = G

        for deme in graph.demes:
            if _t(deme.start_time) <= _t(deme.end_time):
                raise ValueError(f"population {deme.name} lasts less than one generation")
        if any(e.selfing_rate or e.cloning_rate for d in graph.demes for e in d.epochs):
            warnings.warn("selfing_rate and cloning_rate are not simulated and are ignored")

    # ---------- what exists at time t ----------------------------------
    def alive(self, t):
        """Names of the populations that exist at time t."""
        return [name for name in self.names
                if _t(self.deme[name].end_time) <= t < _t(self.deme[name].start_time)]

    def size(self, name, t):
        """Size of population `name` at time t (may be a fraction)."""
        for epoch in self.deme[name].epochs:
            start, end = _t(epoch.start_time), _t(epoch.end_time)
            if not end <= t < start:
                continue
            if math.isinf(start) or epoch.start_size == epoch.end_size:
                return epoch.start_size                        # constant epoch
            fraction = (start - t) / (start - end)             # 0 at start, 1 at end
            if epoch.size_function == "exponential":
                return epoch.start_size * (epoch.end_size / epoch.start_size) ** fraction
            if epoch.size_function == "linear":
                return epoch.start_size + (epoch.end_size - epoch.start_size) * fraction
            raise ValueError(f"unsupported size_function: {epoch.size_function}")
        raise ValueError(f"population {name} does not exist at time {t}")

    def int_size(self, name, t):
        """Size rounded to a whole number of gene copies (at least 1)."""
        return max(1, int(round(self.size(name, t))))

    # ---------- splits, merges, migration -------------------------------
    def ancestors(self, name):
        """[(ancestor name, proportion), ...]; empty for the first population(s)."""
        deme = self.deme[name]
        return list(zip(deme.ancestors, deme.proportions))

    def migrations_at(self, t):
        """Continuous migration active at time t: [(source, dest, rate), ...]."""
        return [(m.source, m.dest, m.rate) for m in self.graph.migrations
                if _t(m.end_time) <= t < _t(m.start_time)]

    def pulses_at(self, t):
        """Pulses that happen at exactly time t: [(sources, dest, proportions), ...]."""
        return [(list(p.sources), p.dest, list(p.proportions))
                for p in self.graph.pulses if _t(p.time) == t]

    # ---------- information for plots and reports ----------------------
    def events(self):
        """[(time ago, text)] for splits, merges and pulses (used to mark plots)."""
        groups = {}                                  # (time, kind) -> new population names
        for name in self.names:
            start = _t(self.deme[name].start_time)
            ancestors = self.ancestors(name)
            if math.isinf(start) or not ancestors:
                continue
            kind = "merge" if len(ancestors) > 1 else "split"
            groups.setdefault((start, kind), []).append(name)
        found = [(start, f"{kind} -> {', '.join(names)}")
                 for (start, kind), names in groups.items()]
        for p in self.graph.pulses:
            found.append((_t(p.time), f"pulse {'+'.join(p.sources)}->{p.dest}"))
        return sorted(found, reverse=True)

    def describe(self):
        """Print a readable summary of the demography."""
        print(f"Demography: {len(self.names)} populations, "
              f"simulation runs {self.generations} generations")
        for name in self.names:
            d = self.deme[name]
            start, end = _t(d.start_time), _t(d.end_time)
            first = min(self.generations, start - 1) if not math.isinf(start) else self.generations
            print(f"  {name:<12} exists from {start} to {end} generations ago; "
                  f"size {self.size(name, first):.0f} -> {self.size(name, end):.0f}"
                  f"; ancestors: {self.ancestors(name) or 'none'}")
        for source, dest, rate in sorted({(m.source, m.dest, m.rate) for m in self.graph.migrations}):
            print(f"  migration {source} -> {dest}: rate {rate}")
        for t, text in self.events():
            print(f"  event at {t} generations ago: {text}")

    def _oldest_finite_time(self):
        """Largest finite time mentioned anywhere in the file (0 if none)."""
        times = []
        for deme in self.graph.demes:
            times += [deme.start_time, deme.end_time]
            for epoch in deme.epochs:
                times += [epoch.start_time, epoch.end_time]
        for m in self.graph.migrations:
            times += [m.start_time, m.end_time]
        for p in self.graph.pulses:
            times.append(p.time)
        finite = [_t(x) for x in times if not math.isinf(x)]
        return max(finite) if finite else 0
