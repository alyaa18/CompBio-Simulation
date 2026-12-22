# ##############################################################
# ##  OWNER : PERSON 3                                        ##
# ##  FILE  : simulation/cli.py                               ##
# ##############################################################
"""
PERSON 3 - Command-line interface.

  python -m simulation fixed --N 100 --p0 0.5 --generations 500 --replicates 20 --seed 42
  python -m simulation demes examples/migration.yaml --alleles examples/alleles.yaml --seed 42

Both commands print the fixation / loss report and write
  <out>/frequencies.png   (plot)   and   <out>/frequencies.csv   (all frequencies)
"""

import argparse
import os
import sys

import numpy as np

from simulation.alleles import default_alleles, load_alleles
from simulation.demography import load_demography
from simulation.plotting import plot_result
from simulation.results import print_report, save_csv
from simulation.simulator import run_demes
from simulation.wright_fisher import run_fixed


def build_parser():
    parser = argparse.ArgumentParser(prog="python -m simulation",
                                     description="Evolutionary (Wright-Fisher) simulator")
    sub = parser.add_subparsers(dest="command", required=True)

    fixed = sub.add_parser("fixed", help="one population of fixed size")
    fixed.add_argument("--N", type=int, default=100, help="population size (gene copies)")
    fixed.add_argument("--p0", type=float, default=0.5, help="initial frequency of allele A")
    fixed.add_argument("--generations", type=int, default=500, help="maximum generations")
    fixed.add_argument("--s", type=float, default=0.0, help="selection coefficient of A")

    demes = sub.add_parser("demes", help="demography from a demes file")
    demes.add_argument("demes_file", help="demes YAML file")
    demes.add_argument("--alleles", help="allele YAML file (default: neutral allele A)")
    demes.add_argument("--p0", type=float, default=0.5,
                       help="frequency of A at the start (only without --alleles)")
    demes.add_argument("--s", type=float, default=0.0,
                       help="selection coefficient of A (only without --alleles)")
    demes.add_argument("--generations", type=int, default=None,
                       help="generations to simulate (default: oldest time in the file)")

    for p in (fixed, demes):
        p.add_argument("--replicates", type=int, default=10)
        p.add_argument("--seed", type=int, default=None, help="random seed (reproducible)")
        p.add_argument("--out", default="results", help="output folder")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    seed = args.seed
    if seed is None:                                   # no seed given: pick one and show it
        seed = int(np.random.SeedSequence().entropy % (2 ** 32))
    try:
        if args.command == "fixed":
            result = run_fixed(args.N, args.p0, args.generations,
                               args.replicates, seed, args.s)
        else:
            demography = load_demography(args.demes_file, args.generations)
            demography.describe()
            alleles = (load_alleles(args.alleles) if args.alleles
                       else default_alleles(args.p0, args.s))
            alleles.describe()
            result = run_demes(demography, alleles, args.replicates, seed)
    except Exception as error:                  # bad input file or option
        sys.exit(f"error: {error}")

    print_report(result)
    os.makedirs(args.out, exist_ok=True)
    plot_file = os.path.join(args.out, "frequencies.png")
    csv_file = os.path.join(args.out, "frequencies.csv")
    plot_result(result, plot_file)
    save_csv(result, csv_file)
    print(f"Saved {plot_file} and {csv_file}")


if __name__ == "__main__":
    main()