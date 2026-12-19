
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

    state = apply_pulses(state, demography.pulses_at(t))
    state = apply_continuous(state, demography.migrations_at(t - 1))
    parents = {}
    for name in demography.alive(t - 1):
        if name in state:                                   # existed already
            parents[name] = state[name]
        else:                                               # new: split or merge
            parents[name] = inherit(state, demography.ancestors(name))
    return parents
