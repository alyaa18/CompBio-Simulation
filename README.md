<!-- OWNER: PERSON 3 -->
# Evolutionary Simulator

A simple population-genetic simulator (Python) that tracks allele frequencies across generations:
Wright–Fisher drift in a population of fixed size, demography from [demes](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html) files
(size changes, splits, merges, migration, pulses), multiple alleles, mutation and selection.

## Install

```
pip install git+https://github.com/alyaa18/CompBio-Simulation.git
```
(Python 3.9+. Replace the URL with the address of this repository.)

## Quick start

```
# one population of fixed size: 100 gene copies, allele A starts at 50%, 20 replicates
python -m simulation fixed --N 100 --p0 0.5 --generations 500 --replicates 20 --seed 42

# demography from a demes file, with several alleles, mutation and selection
python -m simulation demes examples/migration.yaml --alleles examples/alleles.yaml --generations 100 --seed 42
```

Each run prints a fixation / loss report and writes `results/frequencies.png` and `results/frequencies.csv`.
The `examples/` folder is in this repository (clone it to use the example files).

## Tests

```
pip install -e ".[test]"
pytest
```

## Documentation

Full manual, equations and references: [documentation.md](documentation.md).
