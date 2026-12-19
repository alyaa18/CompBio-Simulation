# ##############################################################
# ##  OWNER : PERSON 1                                        ##
# ##  FILE  : simulation/plotting.py                          ##
# ##############################################################
"""
PERSON 1 - Plot allele frequencies across generations and populations.

One panel per population. Thin lines = individual replicates,
thick line = mean over replicates, one colour per allele.
Dotted vertical lines mark events (splits, merges, pulses, allele introductions).
"""

import warnings

import matplotlib
matplotlib.use("Agg")                     # draw to files, no window needed
import matplotlib.pyplot as plt
import numpy as np

from simulation.results import reported_alleles


def plot_result(result, out_file):
    """Save the allele-frequency figure to out_file (png)."""
    freqs = result["freqs"]
    populations = result["populations"]
    generations = np.arange(freqs.shape[1])
    shown = reported_alleles(result)
    colours = plt.get_cmap("tab10")

    n_pop = len(populations)
    fig, axes = plt.subplots(1, n_pop, figsize=(5.5 * n_pop, 4.2),
                             sharey=True, squeeze=False)
    for p, ax in enumerate(axes[0]):
        for a in shown:
            colour = colours(a % 10)
            for r in range(freqs.shape[0]):
                ax.plot(generations, freqs[r, :, p, a], color=colour,
                        alpha=0.35, linewidth=0.8)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")           # all-nan = population absent
                mean = np.nanmean(freqs[:, :, p, a], axis=0)
            few = (~np.isnan(mean)).sum() <= 2        # population exists only briefly
            ax.plot(generations, mean, color=colour, linewidth=2.6,
                    label=result["alleles"][a], marker="o" if few else None)
        for generation, text in result["events"]:
            ax.axvline(generation, color="grey", linestyle=":", linewidth=1)
            ax.text(generation, 1.02, text, rotation=90, fontsize=6,
                    va="bottom", ha="right", color="grey")
        ax.set_title(populations[p], pad=40 if result["events"] else 6)
        ax.set_xlabel("generation")
        ax.set_ylim(-0.02, 1.02)
        ax.legend(loc="center right", fontsize=8)
    axes[0][0].set_ylabel("allele frequency")
    fig.tight_layout()
    fig.savefig(out_file, dpi=130)
    plt.close(fig)
