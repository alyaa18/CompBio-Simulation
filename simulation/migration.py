
def inherit(state, ancestors):

    new = 0.0
    for name, proportion in ancestors:
        new = new + proportion * state[name]
    return new


def apply_pulses(state, pulses):

    state = {name: p.copy() for name, p in state.items()}
    for sources, dest, proportions in pulses:
        if dest not in state:
            continue
        new = (1.0 - sum(proportions)) * state[dest]
        for source, proportion in zip(sources, proportions):
            new = new + proportion * state[source]
        state[dest] = new
    return state


def apply_continuous(state, rates):

    new = {name: p.copy() for name, p in state.items()}
    for source, dest, rate in rates:
        if source in state and dest in state:
            new[dest] += rate * (state[source] - state[dest])
    return new


def parent_frequencies(demography, state, t):
    """Frequencies of the parents of generation t-1, for every population alive then.

    1. pulses into populations that already exist (state is at time t)
    2. new populations (split / merge / branch) mix their ancestors
    3. pulses into those new populations
    4. continuous migration between all populations alive at t-1
    """
    pulses = demography.pulses_at(t)
    state = apply_pulses(state, [p for p in pulses if p[1] in state])
    parents = {}
    for name in demography.alive(t - 1):
        if name in state:                                   # existed already
            parents[name] = state[name]
        else:                                               # new population
            parents[name] = inherit(state, demography.ancestors(name))
    new_pulses = [p for p in pulses if p[1] not in state]
    parents = apply_pulses({**state, **parents}, new_pulses)
    parents = {name: parents[name] for name in demography.alive(t - 1)}
    return apply_continuous(parents, demography.migrations_at(t - 1))
