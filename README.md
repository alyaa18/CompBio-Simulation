# Evolutionary Simulator

A simple population-genetic simulator (Python) that tracks allele frequencies across generations:
Wright–Fisher drift in a population of fixed size, demography from [demes](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html) files
(size changes, splits, merges, migration, pulses), multiple alleles, mutation and selection.

## Setup

Requires Python 3.9 or newer and Git.

Get the code (needed for the `examples/` and `tests/` folders):

```
git clone https://github.com/alyaa18/CompBio-Simulation.git
cd CompBio-Simulation
```

```
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -e ".[test]"
```

### Install directly from github (recommended)

```bash
pip install git+https://github.com/alyaa18/CompBio-Simulation.git
```
### The project can also be installed directly from codeberg

```bash
pip install git+https://codeberg.org/Gehad1230026/CompBio-Simulation.git
```

## How to run

Every run prints a fixation / loss report and writes two files into the output folder (default `results/`):
`frequencies.png` (plot) and `frequencies.csv` (all allele frequencies).

### 1. One population of fixed size

```
python -m simulation fixed --N 100 --p0 0.5 --generations 500 --replicates 20 --seed 42
```

| Option | Meaning | Default |
|---|---|---|
| `--N` | population size (gene copies) | 100 |
| `--p0` | initial frequency of allele A | 0.5 |
| `--generations` | maximum number of generations | 500 |
| `--replicates` | number of independent runs | 10 |
| `--s` | selection coefficient of A (0 = drift only) | 0 |
| `--seed` | random seed (same seed = same results) | random, printed in the report |
| `--out` | output folder | `results` |

### 2. Demography from a demes file

```
# split, then merge (neutral allele A starting at 50%)
python -m simulation demes examples/split_merge.yaml --generations 120 --replicates 10 --seed 1

# two populations with migration + a pulse, with several alleles, mutation and selection
python -m simulation demes examples/migration.yaml --alleles examples/alleles.yaml --generations 100 --replicates 12 --seed 42
```

| Option | Meaning | Default |
|---|---|---|
| first argument | demes YAML file (`examples/constant.yaml`, `exponential.yaml`, `split_merge.yaml`, `migration.yaml`) | required |
| `--alleles` | allele YAML file (`examples/alleles.yaml`) | neutral allele A |
| `--p0`, `--s` | frequency / selection of A when no allele file is given | 0.5, 0 |
| `--generations` | generations to simulate (at least the oldest time in the file) | oldest time in the file |
| `--replicates`, `--seed`, `--out` | as above | 10, random, `results` |

### Reading the output

- **Terminal:** per replicate and allele: `fixed at generation g`, `lost at generation g` or `still segregating`, then a summary count.
- **`results/frequencies.png`:** one panel per population; x = generation, y = allele frequency; thin lines = replicates, thick line = mean, one colour per allele; dotted lines mark events (split, merge, pulse, `+A` = allele appears).
- **`results/frequencies.csv`:** columns `replicate, generation, population, allele, frequency`.

### Reproducibility

The same command with the same `--seed` always gives identical results:

```
python -m simulation fixed --seed 7 --out a
python -m simulation fixed --seed 7 --out b      # a/frequencies.csv == b/frequencies.csv
```

## Tests

```
pytest
```

## Documentation

Full manual, equations and references: [documentation.md](documentation.md).