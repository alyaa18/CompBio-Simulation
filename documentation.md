# Documentation

Evolutionary simulator (Python package `simulation`). Sections 1-9 describe installation, usage, every implemented feature, all equations, the literature used for selection coefficients, the example files, and testing.

**Contents:** 1 Installation · 2 User manual · 3 Wright–Fisher / drift / fixation · 4 Selection and references · 5 Demography · 6 Migration · 7 Alleles and mutation · 8 Example files · 9 Testing and reproducibility

## 1. Installation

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

This installs the package `simulation`, its dependencies (`numpy`, `matplotlib`, `demes`, `pyyaml`) and `pytest`. Check the installation:

```
python -m simulation fixed --N 50 --generations 100 --replicates 3 --seed 1
```

The project can also be installed directly from its Git repository:

```
pip install git+https://github.com/alyaa18/CompBio-Simulation.git
```

The project can also be installed directly from Codeberg:

```
pip install git+https://codeberg.org/Gehad1230026/CompBio-Simulation.git
```

The `examples/` folder is not installed by pip: clone the repository and run the example commands from the project folder.

## 2. User manual and worked examples

The simulator is a command-line program with two commands. Both print a fixation / loss report and write `frequencies.png` and `frequencies.csv` into the `--out` folder (default `results/`).

### Command 1: fixed population size

```
python -m simulation fixed --N 100 --p0 0.5 --generations 500 --replicates 20 --seed 42
```

| Option | Meaning | Default |
|---|---|---|
| `--N` | population size (gene copies) | 100 |
| `--p0` | initial frequency of allele A | 0.5 |
| `--generations` | maximum number of generations | 500 |
| `--replicates` | number of independent runs | 10 |
| `--s` | selection coefficient of A | 0 |
| `--seed` | random seed | random (printed) |
| `--out` | output folder | results |

### Command 2: demography from a demes file

```
python -m simulation demes examples/migration.yaml --alleles examples/alleles.yaml --generations 100 --replicates 12 --seed 42
```

| Option | Meaning | Default |
|---|---|---|
| first argument | demes YAML file | required |
| `--alleles` | allele YAML file | neutral allele A |
| `--p0`, `--s` | frequency and selection of A when no allele file is given | 0.5, 0 |
| `--generations` | generations to simulate | oldest time in the file |
| `--replicates`, `--seed`, `--out` | as above | |

### Reading the results

* **Terminal:** for each replicate and allele: `fixed at generation g`, `lost at generation g` or `still segregating (frequency x)`, then a summary count. With several populations the frequency is the size-weighted mean over all existing populations.
* **frequencies.png:** one panel per population, x = generation (0 = start of the simulation), y = allele frequency. Thin lines are replicates, the thick line is the mean, one colour per allele. Dotted vertical lines mark events (split, merge, pulse, `+A` = allele A appears). A population that does not exist at some generation is simply not drawn.
* **frequencies.csv:** columns `replicate, generation, population, allele, frequency`.

### Worked example (neutral drift, 10 replicates, seed 42)

```
python -m simulation fixed --N 100 --p0 0.5 --generations 500 --replicates 10 --seed 42
```
Seven of ten replicates end with A fixed and three with A lost. Running the same command again gives identical numbers.

### Allele file format

```yaml
wild_type: WT                  # reference allele, selection coefficient 0
alleles:
  A:
    start_time: 50             # generations ago when the allele appears (omit = start)
    population: pop1           # where it appears (omit = first population that exists then)
    frequency: 0.05            # frequency when introduced (omit = one copy, 1/N)
    selection: 0.05            # s: >0 beneficial, 0 neutral, <0 deleterious
mutation:
  - {from: WT, to: A, rate: 1.0e-4}    # write 1.0e-4 or 0.0001, not 1e-4
  - {from: A, to: WT, rate: 1.0e-4}
```
`start_time` uses the same "generations ago" convention as the demes file. The population must exist at that time. Errors (unknown population, rates adding to more than 1, a demes file whose oldest event is older than `--generations`) stop the program with an `error:` message.

## 3. Fixed population size: Wright–Fisher model, drift, fixation and loss

**Model.** One population of constant size `N` (the number of gene copies; haploid model, for diploids use `N = 2 × individuals`). Generation `t+1` is made by sampling `N` gene copies, with replacement, from generation `t`. Only chance (genetic drift) changes allele frequencies.

**Equation (sampling / drift).** With allele frequencies `p = (p_1 … p_k)` in generation `t`, the allele counts of generation `t+1` are

```
counts ~ Multinomial(N, p)          new frequency  p_i' = counts_i / N
```

For two alleles this is a binomial draw: `counts_A ~ Binomial(N, p_A)`. The expected frequency does not change (`E[p'] = p`), but its variance is `p(1-p)/N`, so small populations drift faster. Code: `sampling_step` in `simulation/wright_fisher.py` (`rng.multinomial`).

**Fixation and loss.** An allele is *fixed* when its frequency reaches 1 and *lost* when it reaches 0. Without mutation or migration both states are permanent. For a neutral allele, the probability of fixation equals its initial frequency `p0`, and the average time to absorption grows with `N`. `run_fixed` stops a replicate as soon as it is fixed or lost and fills the remaining generations with the final value. Code: `classify` / `summarise` in `simulation/results.py`. With several populations, the frequency of an allele is the size-weighted mean over all populations that exist (`whole_frequency`); the reported generation is the start of the final run of 1's (fixed) or 0's (lost).

**Inputs of the fixed-size simulator** (`python -m simulation fixed`): `--N` population size, `--p0` initial frequency of allele A, `--generations` maximum number of generations, `--replicates` number of independent runs, `--seed` random seed, `--s` selection coefficient of A (default 0 = drift only).

**Output.** Terminal report (per replicate: fixed / lost / still segregating and the generation), `frequencies.png` (thin lines = replicates, thick line = mean) and `frequencies.csv`.

**Worked example.**

```
python -m simulation fixed --N 100 --p0 0.5 --generations 500 --replicates 10 --seed 42
```

```
Model: fixed   replicates: 10   generations: 500   seed: 42
  replicate   1  allele A: lost at generation 47
  replicate   2  allele A: fixed at generation 120
  ...
Summary:
  allele A: 7 fixed, 3 lost, 0 still segregating
```

## 4. Selection and literature references

**Model.** Allele `i` has a selection coefficient `s_i` and fitness `w_i = 1 + s_i`. The wild type has `s = 0`. Selection is applied to the frequencies *before* sampling:

```
p_i' = p_i · w_i / Σ_j ( p_j · w_j )
```

so beneficial alleles (`s > 0`) are sampled at higher frequency than neutral ones (`s = 0`), which are sampled at higher frequency than deleterious ones (`s < 0`). For two alleles with `s` small, the frequency of A changes by about `s · p(1-p)` per generation. Code: `selection_step` in `simulation/wright_fisher.py`.

**Choice of selection coefficients (literature).**

| Use in examples | s | Source |
|---|---|---|
| Strongly beneficial allele A (lactase persistence, *LCT*) | +0.05 (published range 0.014–0.15 in the CEPH sample, 0.09–0.19 in Scandinavians) | Bersaglieri et al. 2004 |
| Mildly deleterious allele B (new amino-acid mutation) | −0.01 (most new deleterious mutations in humans reduce fitness by between 1/1000 and 1/10; mean about a few percent) | Eyre-Walker, Woolfit & Phelps 2006; Eyre-Walker & Keightley 2007 |
| Neutral allele | 0 | definition |

**References.**

1. Bersaglieri T, Sabeti PC, Patterson N, Vanderploeg T, Schaffner SF, Drake JA, Rhodes M, Reich DE, Hirschhorn JN (2004). Genetic signatures of strong recent positive selection at the lactase gene. *American Journal of Human Genetics* 74(6): 1111–1120. doi:10.1086/421051
2. Eyre-Walker A, Woolfit M, Phelps T (2006). The distribution of fitness effects of new deleterious amino acid mutations in humans. *Genetics* 173(2): 891–900. doi:10.1534/genetics.106.057570
3. Eyre-Walker A, Keightley PD (2007). The distribution of fitness effects of new mutations. *Nature Reviews Genetics* 8: 610–618. doi:10.1038/nrg2146
4. Fisher RA (1930) *The Genetical Theory of Natural Selection*; Wright S (1931) Evolution in Mendelian populations. *Genetics* 16: 97–159 (Wright–Fisher model).

## 5. Demography: demes files, epochs, splits and merges

The command `python -m simulation demes FILE.yaml` reads a file in the standard [demes format](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html) (parsed with the `demes` library) and simulates the demography it describes.

**Population sizes.** The model is haploid: a demes `start_size` / `end_size` of N means N individuals carrying one gene copy each. For a diploid interpretation (as in tools such as msprime), double the sizes in the file. `selfing_rate` and `cloning_rate` are not simulated (a warning is shown).

**Time.** As in demes, times are *generations ago*: larger = older, 0 = present. A population exists for `end_time <= t < start_time`. The simulation starts at the oldest finite time in the file (the oldest split, epoch change, migration or pulse), or at `--generations` if you give a larger number (the oldest population is then simulated for longer). If the file contains no finite time, 100 generations are simulated. Files in other time units are converted to generations.

**Epochs.** Each epoch of a population has a start size and an end size.
- *Constant* (`start_size == end_size`): `N(t) = N`.
- *Exponential*: `N(t) = N_start · (N_end / N_start)^f`, with `f = (start_time − t) / (start_time − end_time)` (f = 0 at the start of the epoch, 1 at its end).
- *Linear* epochs are also supported: `N(t) = N_start + (N_end − N_start) · f`.

The size is rounded to a whole number (at least 1) and used as the sample size in the Wright–Fisher step of that generation. Code: `Demography.size` in `simulation/demography.py`.

**Several populations; splits and merges.** Populations evolve separately (each one does its own sampling). A population with one ancestor is a *split*; with several ancestors and `proportions` it is a *merge* (admixture). A new population starts from a mixture of its ancestors' frequencies:

```
p_new = Σ_i  proportion_i · p_ancestor_i
```
Code: `inherit` in `simulation/migration.py`.

## 6. Migration: continuous rates and pulses

Migrants carry their alleles, so migration changes the allele frequencies of the destination population before sampling.

**Continuous migration** (the `migrations` section of the demes file). With rate `m_s` from source `s` into destination `d` per generation:

```
p_d' = (1 − Σ_s m_s) · p_d + Σ_s m_s · p_s  =  p_d + Σ_s m_s · (p_s − p_d)
```
All populations are updated from the *old* frequencies. Code: `apply_continuous`.

**Pulses** (the `pulses` section). At exactly one time, a proportion `a_i` of the destination comes from source `i`:

```
p_d' = (1 − Σ_i a_i) · p_d + Σ_i a_i · p_source_i
```
Code: `apply_pulses`.

**Order within one generation.** pulses → inheritance by new populations (then any pulse into them) → continuous migration → selection → mutation → sampling → introduction of new alleles. `parent_frequencies` in `simulation/migration.py` returns the parents' frequencies for all populations of the next generation.

## 7. Multiple alleles, introduction and mutation

**Multiple alleles.** Allele 0 is the wild type; the other alleles are listed in the allele file. The state of a population is the vector of allele frequencies `p = (p_0 … p_k)`, summing to 1.

**Allele introduction.** At generation `start_time` the allele is created in its origin population at frequency `f`; all other alleles are scaled by `(1 − f)`:

```
p_new = f      p_i' = p_i · (1 − f)  for every other allele i
```
`f` defaults to `1/N` (one copy). Before its start time an allele does not exist: mutation to or from it is ignored (`AlleleSet.available`). From its start time on, it follows selection, mutation, drift and migration like every other allele. Alleles that appear in a population move to the others by migration.

**Mutation.** `M[i][j]` is the probability that a copy of allele `i` becomes allele `j` in one generation (`rate` in the file; `M[i][i] = 1 − Σ_j rate_ij`, rows sum to 1). With frequencies `p` before mutation:

```
p_j' = Σ_i p_i · M[i][j]
```
You can define mutation from the wild type to specific alleles, from specific alleles back to the wild type, or between any two alleles. Code: `mutation_matrix` and `mutation_step` in `simulation/alleles.py`.

**Full life cycle of one generation, one population** (`simulation/simulator.py`):
migration / inheritance → selection → mutation → sampling of `N` gene copies → introduction of alleles whose start time is reached.

## 8. Example demes files

| File | Describes | Command |
|---|---|---|
| `examples/constant.yaml` | one population, size 200 | `python -m simulation demes examples/constant.yaml --generations 300 --seed 1` |
| `examples/exponential.yaml` | size 100 until 50 generations ago, then exponential growth to 1000 | `python -m simulation demes examples/exponential.yaml --seed 1` |
| `examples/split_merge.yaml` | ancestral population splits into popA and popB (100 generations ago); they merge 40 generations ago | `python -m simulation demes examples/split_merge.yaml --generations 120 --seed 1` |
| `examples/migration.yaml` | two populations, continuous migration 0.01 both ways + a pulse (20%) from pop1 to pop2 at 20 generations ago | `python -m simulation demes examples/migration.yaml --alleles examples/alleles.yaml --generations 100 --seed 1` |

Without `--alleles`, a neutral allele `A` starts at frequency `--p0` (default 0.5) in the first population. To write your own demes file, copy one of these and edit the sizes, times and names (see the demes specification for all options). Your allele file must use population names that exist in the demes file.

## 9. Testing and reproducibility

**Random seed.** All randomness comes from one `numpy.random.default_rng(seed)`. The same seed (and the same input files and options) gives exactly the same frequencies; this is tested for both commands. If `--seed` is not given a random seed is chosen and printed in the report line (`seed: ...`) so any run can be repeated.

```
python -m simulation fixed --seed 7 --out a
python -m simulation fixed --seed 7 --out b      # a/frequencies.csv is identical to b/frequencies.csv
```

**Tests.** From the project folder:

```
pytest
```
The tests (44) cover: selection ordering and exact values, sampling, neutral fixation probability ≈ initial frequency, seed reproducibility, constant / exponential sizes, split and merge inheritance, continuous migration and pulse formulas, every example demes file, allele loading and validation, mutation matrix, allele introduction time and place, mutation creating a new allele at the expected rate, and both command-line commands end to end.