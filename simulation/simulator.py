# ##############################################################
# ##  OWNER : PERSON 3                                        ##
# ##  FILE  : simulation/simulator.py                         ##
# ##############################################################
"""
PERSON 3 - The main simulation loop (integrates Person 1 + Person 2 + Person 3).

For every replicate, for every generation, for every population:

   1. parents  = migration.parent_frequencies(...)    Person 2: pulses, migration, splits, merges
   2. p = selection_step(parents, s)                  Person 1: natural selection
   3. p = mutation_step(p, M)                         Person 3: mutation
   4. p = sampling_step(p, N, rng)                    Person 1: genetic drift (N from the demography)
   5. alleles.introduce(...)                          Person 3: new alleles appear at their start time
"""

import numpy as np

from simulation.alleles import mutation_step
from simulation.migration import parent_frequencies
from simulation.results import make_result
from simulation.wright_fisher import sampling_step, selection_step


def run_demes(demography, alleles, replicates=1, seed=None):
    """Simulate the demography (demes file) with the given alleles.

    demography : Demography (demography.py)
    alleles    : AlleleSet (alleles.py)
    Returns a Result dictionary (see results.make_result).
    """
    if replicates < 1:
        raise ValueError("replicates must be at least 1")
    G = demography.generations
    alleles.validate(demography)
    alleles.mutation_matrix()                    # fail early if the rates are invalid
    n_alleles = len(alleles.names)
    populations = demography.names
    rng = np.random.default_rng(seed)

    # population sizes per generation (the same in every replicate)
    sizes = np.zeros((G + 1, len(populations)))
    for g in range(G + 1):
        for name in demography.alive(G - g):
            sizes[g, populations.index(name)] = demography.int_size(name, G - g)

    freqs = np.full((replicates, G + 1, len(populations), n_alleles), np.nan)

    for r in range(replicates):
        # generation 0 = time G: everybody is wild type, then alleles starting now appear
        state = {}
        for name in demography.alive(G):
            start = np.zeros(n_alleles)
            start[0] = 1.0
            state[name] = start
        alleles.introduce(state, G, demography)
        _record(freqs, r, 0, state, populations)

        for g in range(1, G + 1):
            t = G - g + 1                                    # time of the parents
            parents = parent_frequencies(demography, state, t)            # Person 2
            M = alleles.mutation_matrix(alleles.available(t, G))          # Person 3
            state = {}
            for name, p in parents.items():
                p = selection_step(p, alleles.selection)                  # Person 1
                p = mutation_step(p, M)                                   # Person 3
                state[name] = sampling_step(p, demography.int_size(name, t - 1), rng)  # Person 1
            alleles.introduce(state, t - 1, demography)                   # Person 3
            _record(freqs, r, g, state, populations)

    events = [(G - t, text) for t, text in demography.events() if 0 <= t <= G]
    events += alleles.events(G)
    return make_result(freqs, sizes, populations, alleles.names, events,
                       seed=seed, model="demes")


def _record(freqs, replicate, generation, state, populations):
    """Store the current frequencies of every existing population."""
    for name, p in state.items():
        freqs[replicate, generation, populations.index(name)] = p
