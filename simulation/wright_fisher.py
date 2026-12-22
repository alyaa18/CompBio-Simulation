# ##############################################################
# ##  OWNER : PERSON 1                                        ##
# ##  FILE  : simulation/wright_fisher.py                     ##
# ##############################################################
"""
PERSON 1 - Wright-Fisher model: genetic drift, selection, fixed population size.

Three small building blocks (used by everybody):
  selection_step(freqs, s)   -> frequencies after natural selection
  sampling_step(freqs, N, rng) -> frequencies of the next generation (DRIFT)
  run_fixed(...)             -> Requirement 1: one population of constant size

Allele index 0 is the "wild type" and the other alleles follow.
Frequencies are numpy arrays that always sum to 1.
"""

import numpy as np

from simulation.results import make_result


def selection_step(freqs, s):
    """Natural selection. Allele i has fitness w_i = 1 + s_i.

        p_i' = p_i * w_i / (sum_j p_j * w_j)

    freqs : array of allele frequencies (sums to 1)
    s     : array of selection coefficients, same length (wild type = 0)
    """
    fitness = 1.0 + np.asarray(s, dtype=float)
    weighted = freqs * fitness
    return weighted / weighted.sum()


def sampling_step(freqs, N, rng):
    """Wright-Fisher sampling (genetic drift).

    The next generation has N gene copies. Each copy is drawn independently
    from the current frequencies, so the allele counts follow a multinomial
    distribution:   counts ~ Multinomial(N, freqs),   new freq = counts / N
    """
    freqs = freqs / freqs.sum()          # normalize in case of rounding errors
    counts = rng.multinomial(N, freqs)      
    return counts / N


def run_fixed(N, p0, generations, replicates=1, seed=None, s=0.0):
    """Requirement 1: one population of constant size N (drift, optional selection).

    N           : population size (number of gene copies, haploid model)
    p0          : initial frequency of allele "A"
    generations : MAXIMUM number of generations
    replicates  : number of independent runs
    seed        : random seed (same seed -> identical results)
    s           : selection coefficient of allele A (0 = pure drift)

    A replicate stops as soon as A is fixed (frequency 1) or lost (frequency 0);
    its remaining generations are filled with that final value.
    Returns a Result dictionary (see results.make_result).
    """
    if N < 1 or generations < 1 or replicates < 1:
        raise ValueError("N, generations and replicates must be at least 1")
    if not 0.0 <= p0 <= 1.0:
        raise ValueError("p0 must be between 0 and 1")

    if not s > -1.0:
        raise ValueError("s must be greater than -1")

    rng = np.random.default_rng(seed)
    selection = np.array([0.0, s])                       # [wild type, A]
    freqs = np.zeros((replicates, generations + 1, 1, 2))

    for r in range(replicates):
        p = np.array([1.0 - p0, p0])
        freqs[r, 0, 0] = p
        for g in range(1, generations + 1):
            if p[1] == 0.0 or p[1] == 1.0:               # fixed or lost: stop
                freqs[r, g:, 0] = p
                break
            p = selection_step(p, selection)
            p = sampling_step(p, N, rng)
            freqs[r, g, 0] = p

    sizes = np.full((generations + 1, 1), N)
    return make_result(freqs, sizes, ["pop1"], ["wild_type", "A"],
                       events=[], seed=seed, model="fixed")
