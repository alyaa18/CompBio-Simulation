# ##############################################################
# ##  OWNER : PERSON 3                                        ##
# ##  FILE  : simulation/alleles.py                           ##
# ##############################################################
"""
PERSON 3 - Multiple alleles: introduction time/place, mutation, selection settings.

Allele index 0 is always the WILD TYPE (selection coefficient 0).
Every other allele has a name, a selection coefficient s, and an introduction:
when it appears (start_time, generations ago) and in which population.

Allele file (YAML) example:
    wild_type: WT
    alleles:
      A: {start_time: 50, population: pop1, frequency: 0.1, selection: 0.05}
    mutation:
      - {from: WT, to: A, rate: 1.0e-4}

Main entry points:
  load_alleles(path) / default_alleles(p0, s)  -> AlleleSet
  AlleleSet.mutation_matrix()                  -> matrix M used by mutation_step
  mutation_step(freqs, M)                      -> frequencies after mutation
  AlleleSet.introduce(state, t, demography)    -> add alleles that appear at time t
"""

import numpy as np
import yaml


def _number(value):
    """YAML reads 1e-4 as text; this turns numbers and numeric text into floats."""
    return float(value)


class AlleleSet:
    def __init__(self, names, selection, introductions, mutations):
        self.names = list(names)                       # names[0] = wild type
        self.selection = np.array(selection, dtype=float)
        self.introductions = introductions             # list of dicts (see load_alleles)
        self.mutations = mutations                     # list of (from_index, to_index, rate)

    # ---------- mutation -------------------------------------------------
    def available(self, t, generations):
        """Which alleles already exist at time t (generations ago)?
        The wild type always does; another allele exists from its start_time on."""
        flags = [True] * len(self.names)
        for intro in self.introductions:
            start = generations if intro["time"] is None else int(intro["time"])
            flags[intro["allele"]] = start >= t
        return flags

    def mutation_matrix(self, available=None):
        """Matrix M with M[i, j] = probability that allele i mutates to allele j
        in one generation. Every row sums to 1.
        Mutations from / to alleles that do not exist yet (available[i] False)
        are ignored."""
        n = len(self.names)
        M = np.eye(n)
        for i, j, rate in self.mutations:
            if available is not None and not (available[i] and available[j]):
                continue
            M[i, j] += rate
            M[i, i] -= rate
        if (M < -1e-12).any():
            raise ValueError("mutation rates leaving one allele add up to more than 1")
        return M

    # ---------- introduction of new alleles ------------------------------
    def validate(self, demography):
        """Check the introductions against the demography (clear error messages)."""
        G = demography.generations
        for intro in self.introductions:
            name = self.names[intro["allele"]]
            f = intro["frequency"]
            if f is not None and not 0.0 <= f <= 1.0:
                raise ValueError(f"allele {name}: frequency must be between 0 and 1")
            if not self.selection[intro["allele"]] > -1.0:
                raise ValueError(f"allele {name}: selection must be greater than -1")
            time = G if intro["time"] is None else int(intro["time"])
            if not 0 <= time <= G:
                raise ValueError(f"allele {name}: start_time {time} must be between 0 and {G}")
            pop = intro["population"]
            if pop is not None and pop not in demography.alive(time):
                raise ValueError(f"allele {name}: population {pop} does not exist "
                                 f"{time} generations ago")

    def introduce(self, state, t, demography):
        """Add every allele whose start time is t. `state` is changed in place.

        The allele is created at frequency f in its origin population:
            p_new_allele = f,   all other alleles are scaled by (1 - f)
        f defaults to 1/N (a single copy).
        """
        G = demography.generations
        for intro in self.introductions:
            time = G if intro["time"] is None else int(intro["time"])
            if time != t:
                continue
            pop = intro["population"] or demography.alive(t)[0]
            f = intro["frequency"]
            if f is None:
                f = 1.0 / demography.int_size(pop, t)
            state[pop] = state[pop] * (1.0 - f)
            state[pop][intro["allele"]] += f

    def events(self, generations):
        """[(generation, text)] marking when alleles appear (for the plot)."""
        found = []
        for intro in self.introductions:
            time = generations if intro["time"] is None else int(intro["time"])
            found.append((generations - time, f"+{self.names[intro['allele']]}"))
        return found

    def describe(self):
        print(f"Alleles: {self.names} (first = wild type)")
        for i, name in enumerate(self.names):
            print(f"  {name}: selection coefficient s = {self.selection[i]}")
        for intro in self.introductions:
            print(f"  {self.names[intro['allele']]} appears {'at the start' if intro['time'] is None else intro['time']} "
                  f"in {intro['population'] or 'the first population'}")
        for i, j, rate in self.mutations:
            print(f"  mutation {self.names[i]} -> {self.names[j]}: rate {rate}")


def mutation_step(freqs, M):
    """Mutation:   p_j' = sum_i p_i * M[i, j]   (a vector-matrix product)."""
    return freqs @ M


def load_alleles(path):
    """Read an allele YAML file and return an AlleleSet."""
    with open(path) as handle:
        data = yaml.safe_load(handle) or {}
    names = [str(data.get("wild_type", "WT"))]
    selection = [0.0]
    introductions = []
    alleles = data.get("alleles") or {}
    if not isinstance(alleles, dict):
        raise ValueError("'alleles' must be a mapping of name: {settings}")
    for name, spec in alleles.items():
        spec = spec or {}
        unknown = set(spec) - {"start_time", "population", "frequency", "selection"}
        if unknown:
            raise ValueError(f"allele {name}: unknown setting(s) {sorted(unknown)}")
        names.append(str(name))
        selection.append(_number(spec.get("selection", 0.0)))
        frequency = spec.get("frequency")
        introductions.append({
            "allele": len(names) - 1,
            "time": spec.get("start_time"),
            "population": spec.get("population"),
            "frequency": None if frequency is None else _number(frequency),
        })
    if len(set(names)) != len(names):
        raise ValueError("allele names must be unique")
    index = {name: i for i, name in enumerate(names)}
    mutations = []
    for entry in data.get("mutation") or []:
        try:
            mutations.append((index[str(entry["from"])], index[str(entry["to"])],
                              _number(entry["rate"])))
        except KeyError as error:
            raise ValueError(f"mutation entry {entry} uses an unknown allele or "
                             f"misses 'from'/'to'/'rate': {error}")
    return AlleleSet(names, selection, introductions, mutations)


def default_alleles(p0=0.5, s=0.0):
    """Two alleles: wild type + "A" present from the start at frequency p0."""
    intro = {"allele": 1, "time": None, "population": None, "frequency": p0}
    return AlleleSet(["wild_type", "A"], [0.0, s], [intro], [])
