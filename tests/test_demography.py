
"""PERSON 2 - tests for demography.py and migration.py.  Run: pytest"""

import glob
import os

import numpy as np
import pytest

from simulation.demography import load_demography
from simulation.migration import (apply_continuous, apply_pulses, inherit,
                                  parent_frequencies)

EXAMPLES = os.path.join(os.path.dirname(__file__), "..", "examples")


def load(name, generations=None):
    return load_demography(os.path.join(EXAMPLES, name), generations)


def test_constant_size():
    d = load("constant.yaml")
    assert d.alive(50) == ["pop1"]
    assert d.size("pop1", 0) == d.size("pop1", 99) == 200
    assert d.generations == 100                    


def test_exponential_growth_endpoints_and_middle():
    d = load("exponential.yaml")
    assert d.generations == 50
    assert d.size("pop1", 50) == 100               
    assert d.size("pop1", 49) < d.size("pop1", 25) < d.size("pop1", 1)
    assert round(d.size("pop1", 0)) == 1000
    # halfway in time: 100 * (1000/100)^0.5 = 316.2
    assert abs(d.size("pop1", 25) - 100 * 10 ** 0.5) < 1


def test_generations_must_cover_the_oldest_event():
    with pytest.raises(ValueError):
        load("split_merge.yaml", generations=50)
    assert load("split_merge.yaml", generations=300).generations == 300


def test_split_and_merge_structure():
    d = load("split_merge.yaml")
    assert d.generations == 100
    assert d.alive(100) == ["ancestral"]
    assert d.alive(99) == ["popA", "popB"]
    assert d.alive(40) == ["popA", "popB"] or d.alive(41) == ["popA", "popB"]
    assert d.alive(39) == ["merged"]
    assert d.ancestors("popA") == [("ancestral", 1.0)]
    assert d.ancestors("merged") == [("popA", 0.5), ("popB", 0.5)]


def test_split_children_inherit_ancestor_frequencies():
    d = load("split_merge.yaml")
    state = {"ancestral": np.array([0.7, 0.3])}
    parents = parent_frequencies(d, state, 100)
    assert set(parents) == {"popA", "popB"}
    assert np.allclose(parents["popA"], [0.7, 0.3])


def test_merge_averages_the_parents():
    d = load("split_merge.yaml")
    state = {"popA": np.array([1.0, 0.0]), "popB": np.array([0.0, 1.0])}
    parents = parent_frequencies(d, state, 40)
    assert list(parents) == ["merged"]
    assert np.allclose(parents["merged"], [0.5, 0.5])


def test_inherit_formula():
    state = {"a": np.array([1.0, 0.0]), "b": np.array([0.0, 1.0])}
    assert np.allclose(inherit(state, [("a", 0.25), ("b", 0.75)]), [0.25, 0.75])


def test_continuous_migration_formula():
    state = {"pop1": np.array([1.0, 0.0]), "pop2": np.array([0.0, 1.0])}
    new = apply_continuous(state, [("pop1", "pop2", 0.1)])
    assert np.allclose(new["pop2"], [0.1, 0.9])   
    assert np.allclose(new["pop1"], [1.0, 0.0])    


def test_pulse_formula():
    state = {"pop1": np.array([1.0, 0.0]), "pop2": np.array([0.0, 1.0])}
    new = apply_pulses(state, [(["pop1"], "pop2", [0.2])])
    assert np.allclose(new["pop2"], [0.2, 0.8])
    assert np.allclose(state["pop2"], [0.0, 1.0])  


def test_migration_file_has_rates_and_a_pulse_at_the_right_time():
    d = load("migration.yaml")
    assert sorted(d.migrations_at(30)) == [("pop1", "pop2", 0.01), ("pop2", "pop1", 0.01)]
    assert d.pulses_at(20) == [(["pop1"], "pop2", [0.2])]
    assert d.pulses_at(21) == []


def test_pulse_is_applied_inside_parent_frequencies():
    d = load("migration.yaml")
    state = {"pop1": np.array([1.0, 0.0]), "pop2": np.array([0.0, 1.0])}
    at_pulse = parent_frequencies(d, state, 20)
    no_pulse = parent_frequencies(d, state, 21)
    assert at_pulse["pop2"][0] > no_pulse["pop2"][0] + 0.15


def test_every_example_demes_file_loads():
    files = [f for f in glob.glob(os.path.join(EXAMPLES, "*.yaml")) if "alleles" not in f]
    assert len(files) >= 4
    for path in files:
        d = load_demography(path)
        assert d.alive(d.generations)             
        assert d.alive(0)                         


def test_pulse_into_a_population_born_at_the_same_time(tmp_path):
    f = tmp_path / "p.yaml"
    f.write_text("time_units: generations\ndemes:\n"
                 "  - {name: x, epochs: [{start_size: 100}]}\n"
                 "  - {name: y, epochs: [{start_size: 100}]}\n"
                 "  - {name: c, ancestors: [y], start_time: 10, epochs: [{start_size: 100}]}\n"
                 "pulses: [{sources: [x], dest: c, time: 10, proportions: [0.5]}]\n")
    state = {"x": np.array([0.0, 1.0]), "y": np.array([1.0, 0.0])}
    parents = parent_frequencies(load_demography(f), state, 10)
    assert np.allclose(parents["c"], [0.5, 0.5])


def test_migration_acts_in_the_first_generation_of_a_new_population(tmp_path):
    f = tmp_path / "m.yaml"
    f.write_text("time_units: generations\ndemes:\n"
                 "  - {name: x, epochs: [{start_size: 100}]}\n"
                 "  - {name: y, epochs: [{start_size: 100}]}\n"
                 "  - {name: c, ancestors: [y], start_time: 10, epochs: [{start_size: 100}]}\n"
                 "migrations: [{source: x, dest: c, rate: 0.2}]\n")
    state = {"x": np.array([0.0, 1.0]), "y": np.array([1.0, 0.0])}
    parents = parent_frequencies(load_demography(f), state, 10)
    assert np.allclose(parents["c"], [0.8, 0.2])
