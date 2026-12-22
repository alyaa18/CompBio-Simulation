# ##############################################################
# ##  OWNER : PERSON 3                                        ##
# ##  FILE  : tests/test_simulator.py                         ##
# ##############################################################
"""PERSON 3 - tests for alleles.py, simulator.py and cli.py (integration).  Run: pytest"""

import os

import numpy as np
import pytest

from simulation.alleles import default_alleles, load_alleles, mutation_step
from simulation.cli import main
from simulation.demography import load_demography
from simulation.results import summarise, whole_frequency
from simulation.simulator import run_demes

EXAMPLES = os.path.join(os.path.dirname(__file__), "..", "examples")


def path(name):
    return os.path.join(EXAMPLES, name)


def test_load_alleles_example():
    alleles = load_alleles(path("alleles.yaml"))
    assert alleles.names == ["WT", "A", "B"]
    assert list(alleles.selection) == [0.0, 0.05, -0.01]
    assert alleles.introductions[0]["time"] == 50
    assert alleles.introductions[1]["population"] == "pop2"


def test_mutation_matrix_rows_sum_to_one_and_step_moves_frequency():
    alleles = load_alleles(path("alleles.yaml"))
    M = alleles.mutation_matrix()
    assert np.allclose(M.sum(axis=1), 1.0)
    p = mutation_step(np.array([1.0, 0.0, 0.0]), M)
    assert np.isclose(p[1], 1e-4) and np.isclose(p[2], 1e-3) and np.isclose(p.sum(), 1.0)


def test_mutation_ignores_alleles_that_do_not_exist_yet():
    alleles = load_alleles(path("alleles.yaml"))            # A starts 50 ago, B 40 ago
    assert alleles.available(60, 60) == [True, False, False]
    assert alleles.available(50, 60) == [True, True, False]
    assert alleles.available(40, 60) == [True, True, True]
    M = alleles.mutation_matrix(alleles.available(60, 60))
    assert np.allclose(M, np.eye(3))                         # nothing can mutate yet


def test_too_large_mutation_rate_is_rejected(tmp_path):
    f = tmp_path / "a.yaml"
    f.write_text("alleles:\n  A: {}\nmutation:\n  - {from: WT, to: A, rate: 1.5}\n")
    with pytest.raises(ValueError):
        load_alleles(f).mutation_matrix()


def test_allele_appears_at_its_start_time_in_its_population():
    d = load_demography(path("migration.yaml"))              # G = 60
    alleles = load_alleles(path("alleles.yaml"))             # A at t=50 in pop1
    result = run_demes(d, alleles, replicates=1, seed=1)
    pops = result["populations"]
    A = result["alleles"].index("A")
    g_appear = 60 - 50                                       # generation 10
    assert result["freqs"][0, g_appear - 1, pops.index("pop1"), A] == 0.0
    assert result["freqs"][0, g_appear, pops.index("pop1"), A] == pytest.approx(0.05)
    assert result["freqs"][0, g_appear, pops.index("pop2"), A] == 0.0


def test_frequencies_sum_to_one_and_absent_populations_are_nan():
    d = load_demography(path("split_merge.yaml"))
    result = run_demes(d, default_alleles(0.5), replicates=2, seed=1)
    f = result["freqs"]
    pops = result["populations"]
    assert np.isnan(f[:, 0, pops.index("popA")]).all()       # popA does not exist at the start
    assert np.isnan(f[:, -1, pops.index("ancestral")]).all()
    existing = ~np.isnan(f[..., 0])
    assert np.allclose(f.sum(axis=3)[existing], 1.0)


def test_same_seed_reproducible_for_demes():
    d = load_demography(path("migration.yaml"))
    alleles = load_alleles(path("alleles.yaml"))
    a = run_demes(d, alleles, 3, seed=11)["freqs"]
    b = run_demes(d, alleles, 3, seed=11)["freqs"]
    c = run_demes(d, alleles, 3, seed=12)["freqs"]
    assert np.array_equal(a, b, equal_nan=True)
    assert not np.array_equal(a, c, equal_nan=True)


def test_selection_order_with_huge_population(tmp_path):
    """Beneficial > neutral > deleterious (huge N so drift is negligible)."""
    demes_file = tmp_path / "big.yaml"
    demes_file.write_text("time_units: generations\ndemes:\n"
                          "  - name: pop1\n    epochs:\n      - start_size: 1000000\n")
    alleles_file = tmp_path / "al.yaml"
    alleles_file.write_text(
        "wild_type: WT\nalleles:\n  good: {frequency: 0.3, selection: 0.05}\n"
        "  neutral: {frequency: 0.3}\n  bad: {frequency: 0.1, selection: -0.05}\n")
    d = load_demography(demes_file, generations=40)
    # introduce all alleles at the start; frequencies must rank by fitness
    result = run_demes(d, load_alleles(alleles_file), 1, seed=1)
    final = result["freqs"][0, -1, 0]
    names = result["alleles"]
    freq = dict(zip(names, final))
    # relative to the neutral allele: good grew, bad shrank
    assert freq["good"] / freq["neutral"] > 1.0 > freq["bad"] / freq["neutral"]


def test_mutation_creates_a_missing_allele(tmp_path):
    demes_file = tmp_path / "big.yaml"
    demes_file.write_text("time_units: generations\ndemes:\n"
                          "  - name: pop1\n    epochs:\n      - start_size: 1000000\n")
    alleles_file = tmp_path / "al.yaml"
    alleles_file.write_text("alleles:\n  M: {frequency: 0.0}\n"
                            "mutation:\n  - {from: WT, to: M, rate: 0.01}\n")
    d = load_demography(demes_file, generations=50)
    result = run_demes(d, load_alleles(alleles_file), 1, seed=1)
    m_freq = result["freqs"][0, -1, 0, 1]
    assert 0.3 < m_freq < 0.5          # 1 - 0.99**50 = 0.395 (expected, tiny drift)


def test_migration_moves_an_allele_into_the_other_population():
    d = load_demography(path("migration.yaml"))
    alleles = load_alleles(path("alleles.yaml"))
    result = run_demes(d, alleles, 20, seed=2)
    A = result["alleles"].index("A")
    pop2 = result["populations"].index("pop2")
    # A starts only in pop1; by the end it can reach pop2 (migration, pulse, mutation)
    assert np.nanmax(result["freqs"][:, :, pop2, A]) > 0.0


def test_whole_frequency_and_summary_for_demes():
    d = load_demography(path("split_merge.yaml"))
    result = run_demes(d, default_alleles(0.5), 4, seed=3)
    assert whole_frequency(result).shape == (4, 101, 2)
    assert len(summarise(result)) == 4


def test_cli_fixed_end_to_end_and_reproducible(tmp_path):
    out1, out2 = tmp_path / "r1", tmp_path / "r2"
    main(["fixed", "--N", "50", "--generations", "100", "--replicates", "4",
          "--seed", "5", "--out", str(out1)])
    main(["fixed", "--N", "50", "--generations", "100", "--replicates", "4",
          "--seed", "5", "--out", str(out2)])
    assert (out1 / "frequencies.png").exists()
    assert (out1 / "frequencies.csv").read_text() == (out2 / "frequencies.csv").read_text()


def test_cli_demes_end_to_end(tmp_path):
    out = tmp_path / "r"
    main(["demes", path("migration.yaml"), "--alleles", path("alleles.yaml"),
          "--replicates", "3", "--seed", "1", "--out", str(out)])
    assert (out / "frequencies.png").exists() and (out / "frequencies.csv").exists()


def test_cli_reports_clear_error_for_bad_file(tmp_path):
    with pytest.raises(SystemExit):
        main(["demes", str(tmp_path / "missing.yaml"), "--out", str(tmp_path)])


@pytest.mark.parametrize("spec", ["{frequency: 1.5}", "{selection: -2}", "{selektion: 0.1}"])
def test_cli_rejects_bad_allele_settings(tmp_path, spec):
    f = tmp_path / "a.yaml"
    f.write_text("alleles:\n  A: " + spec + "\n")
    with pytest.raises(SystemExit, match="error"):
        main(["demes", path("constant.yaml"), "--alleles", str(f), "--out", str(tmp_path)])


def test_cli_returns_nothing_so_the_installed_command_exits_cleanly(tmp_path):
    assert main(["fixed", "--generations", "5", "--out", str(tmp_path)]) is None
