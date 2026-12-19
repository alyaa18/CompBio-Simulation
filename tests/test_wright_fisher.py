# ############################################################
# ##  OWNER : PERSON 1                                      ##
# ##  FILE  : tests/test_wright_fisher.py                   ##
# ############################################################
"""PERSON 1 - tests for wright_fisher.py, results.py and plotting.py.  Run: pytest"""

import numpy as np

from simulation.plotting import plot_result
from simulation.results import classify, save_csv, summarise
from simulation.wright_fisher import run_fixed, sampling_step, selection_step


def test_selection_neutral_changes_nothing():
    p = np.array([0.7, 0.3])
    assert np.allclose(selection_step(p, [0.0, 0.0]), p)


def test_selection_order_beneficial_neutral_deleterious():
    p = np.array([1 / 3, 1 / 3, 1 / 3])          # equal start: only fitness differs
    after = selection_step(p, [0.0, 0.1, -0.1])
    assert after[1] > after[0] > after[2]       # beneficial > neutral > deleterious
    assert np.isclose(after.sum(), 1.0)


def test_selection_exact_value():
    # p=0.5, s=0.1: new freq of A = 0.5*1.1 / (0.5*1.0 + 0.5*1.1) = 0.5238095
    assert np.isclose(selection_step(np.array([0.5, 0.5]), [0.0, 0.1])[1], 0.55 / 1.05)


def test_sampling_gives_valid_frequencies():
    rng = np.random.default_rng(1)
    p = sampling_step(np.array([0.2, 0.3, 0.5]), 50, rng)
    assert np.isclose(p.sum(), 1.0)
    assert np.allclose(p * 50, np.round(p * 50))     # counts / N


def test_run_fixed_shape_and_start():
    result = run_fixed(N=50, p0=0.4, generations=30, replicates=5, seed=1)
    assert result["freqs"].shape == (5, 31, 1, 2)
    assert np.allclose(result["freqs"][:, 0, 0, 1], 0.4)
    assert np.allclose(result["freqs"].sum(axis=3), 1.0)


def test_same_seed_same_result_different_seed_differs():
    a = run_fixed(50, 0.5, 100, 5, seed=7)["freqs"]
    b = run_fixed(50, 0.5, 100, 5, seed=7)["freqs"]
    c = run_fixed(50, 0.5, 100, 5, seed=8)["freqs"]
    assert np.array_equal(a, b)
    assert not np.array_equal(a, c)


def test_neutral_fixation_probability_equals_initial_frequency():
    result = run_fixed(N=20, p0=0.3, generations=1000, replicates=500, seed=3)
    status = [row["status"] for row in summarise(result)]
    assert status.count("segregating") == 0
    assert abs(status.count("fixed") / 500 - 0.3) < 0.07


def test_beneficial_allele_fixes_more_often_than_neutral():
    neutral = run_fixed(100, 0.1, 2000, 300, seed=5, s=0.0)
    beneficial = run_fixed(100, 0.1, 2000, 300, seed=5, s=0.1)
    fixed = lambda res: [r["status"] for r in summarise(res)].count("fixed")
    assert fixed(beneficial) > fixed(neutral)


def test_classify():
    assert classify(np.array([0.5, 0.8, 1.0, 1.0])) == ("fixed", 2)
    assert classify(np.array([0.5, 0.2, 0.0, 0.0, 0.0])) == ("lost", 2)
    assert classify(np.array([0.5, 0.4, 0.6])) == ("segregating", None)


def test_fixed_or_lost_replicates_stop_changing():
    result = run_fixed(10, 0.5, 500, 20, seed=2)
    last = result["freqs"][:, -1, 0, 1]
    assert np.all((last == 0.0) | (last == 1.0))      # N small, 500 generations


def test_invalid_input_is_rejected():
    for bad in [dict(N=0, p0=0.5, generations=10), dict(N=10, p0=1.5, generations=10),
                dict(N=10, p0=0.5, generations=0)]:
        try:
            run_fixed(**bad)
            assert False, "should have raised"
        except ValueError:
            pass


def test_plot_and_csv_are_written(tmp_path):
    result = run_fixed(30, 0.5, 50, 3, seed=1)
    plot_result(result, tmp_path / "plot.png")
    save_csv(result, tmp_path / "freq.csv")
    assert (tmp_path / "plot.png").stat().st_size > 1000
    assert len((tmp_path / "freq.csv").read_text().splitlines()) == 1 + 3 * 51 * 2
