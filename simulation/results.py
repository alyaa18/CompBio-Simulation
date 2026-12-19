# ##############################################################
# ##  OWNER : PERSON 1                                        ##
# ##  FILE  : simulation/results.py                           ##
# ##############################################################
"""
PERSON 1 - The Result dictionary, fixation / loss detection, text report, CSV.

A Result is a plain dictionary shared by ALL simulators and output functions:
  "freqs"       : numpy array (replicates, generations+1, populations, alleles)
                  (nan = population does not exist at that generation)
  "sizes"       : numpy array (generations+1, populations)  (0 = does not exist)
  "populations" : list of population names
  "alleles"     : list of allele names (index 0 = wild type)
  "events"      : list of (generation, text), e.g. splits, pulses, introductions
  "seed", "model"
"""

import csv

import numpy as np

TOLERANCE = 1e-12   # a frequency is considered 0 if <= TOLERANCE, and 1 if >= 1 - TOLERANCE


def make_result(freqs, sizes, populations, alleles, events, seed, model):
    """Pack everything a simulator produced into one dictionary."""
    return {
        "freqs": freqs,
        "sizes": sizes,
        "populations": list(populations),
        "alleles": list(alleles),
        "events": list(events),
        "seed": seed,
        "model": model,
    }


def reported_alleles(result):
    """Which alleles are shown in plots / reports.

    With only two alleles the second one is just 1 - first, so we show only
    the derived allele; with more alleles we show all of them.
    """
    n = len(result["alleles"])
    return [1] if n == 2 else list(range(n))


def whole_frequency(result):
    """Allele frequency over ALL populations that exist (weighted by size).

    Returns an array (replicates, generations+1, alleles).
    """
    weights = result["sizes"][None, :, :, None]               # absent -> 0
    freqs = np.nan_to_num(result["freqs"])                    # nan -> 0
    return (freqs * weights).sum(axis=2) / weights.sum(axis=2)


def classify(series):
    """Fixation / loss of one allele in one replicate.

    series : frequency of the allele in every generation (1-D array)
    Returns (status, generation):
      ("fixed", g)       frequency is 1 at the end, and stayed 1 since generation g
      ("lost", g)        frequency is 0 at the end, and stayed 0 since generation g
      ("segregating", None)  still polymorphic at the last generation
    """
    final = series[-1]
    if final >= 1.0 - TOLERANCE:
        status, same = "fixed", series >= 1.0 - TOLERANCE
    elif final <= TOLERANCE:
        status, same = "lost", series <= TOLERANCE
    else:
        return "segregating", None
    g = len(series) - 1
    while g > 0 and same[g - 1]:          # walk back to the start of the final run
        g -= 1
    return status, g


def summarise(result):
    """One row per (replicate, allele): status, generation, final frequency."""
    overall = whole_frequency(result)
    rows = []
    for r in range(overall.shape[0]):
        for a in reported_alleles(result):
            status, generation = classify(overall[r, :, a])
            rows.append({"replicate": r + 1, "allele": result["alleles"][a],
                         "status": status, "generation": generation,
                         "final_frequency": overall[r, -1, a]})
    return rows


def print_report(result, max_rows=20):
    """Print the fixation / loss report in the terminal."""
    rows = summarise(result)
    n_rep = result["freqs"].shape[0]
    n_gen = result["freqs"].shape[1] - 1
    print(f"Model: {result['model']}   replicates: {n_rep}   "
          f"generations: {n_gen}   seed: {result['seed']}")
    if n_rep <= max_rows:
        for row in rows:
            if row["status"] == "segregating":
                text = f"still segregating (frequency {row['final_frequency']:.3f})"
            else:
                text = f"{row['status']} at generation {row['generation']}"
            print(f"  replicate {row['replicate']:>3}  allele {row['allele']}: {text}")
    print("Summary:")
    for a in reported_alleles(result):
        name = result["alleles"][a]
        mine = [row["status"] for row in rows if row["allele"] == name]
        print(f"  allele {name}: {mine.count('fixed')} fixed, "
              f"{mine.count('lost')} lost, {mine.count('segregating')} still segregating")


def save_csv(result, out_file):
    """Write every allele frequency to a CSV file (long format)."""
    freqs = result["freqs"]
    with open(out_file, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["replicate", "generation", "population", "allele", "frequency"])
        for r in range(freqs.shape[0]):
            for g in range(freqs.shape[1]):
                for p, pop in enumerate(result["populations"]):
                    if np.isnan(freqs[r, g, p, 0]):
                        continue                      # population does not exist
                    for a, allele in enumerate(result["alleles"]):
                        writer.writerow([r + 1, g, pop, allele, f"{freqs[r, g, p, a]:.6f}"])
