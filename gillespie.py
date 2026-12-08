# Gillespie stochastic simulation of the two-state (telegraph) model of transcription.
import numpy as np


def telegraph_ssa(k_on, k_off, k_tx, gamma, t_end, rng, always_on=False):
    """Exact SSA. Returns event times, mRNA counts and promoter states."""
    t, m, on = 0.0, 0, 1 if always_on else 0
    times, counts, states = [0.0], [0], [on]
    while t < t_end:
        rates = np.array([0.0 if always_on else (k_off if on else k_on),  # promoter switch
                          k_tx if on else 0.0,                            # transcription
                          gamma * m])                                     # degradation
        total = rates.sum()
        t += rng.exponential(1 / total)
        r = rng.random() * total
        if r < rates[0]:
            on = 1 - on
        elif r < rates[0] + rates[1]:
            m += 1
        else:
            m -= 1
        times.append(t)
        counts.append(m)
        states.append(on)
    return np.array(times), np.array(counts), np.array(states)


def snapshot(times, counts, t):
    return counts[np.searchsorted(times, t, side="right") - 1]


def theory(k_on, k_off, k_tx, gamma):
    # Steady-state mean and Fano factor (variance/mean) of the telegraph model.
    mean = k_tx / gamma * k_on / (k_on + k_off)
    fano = 1 + k_tx * k_off / ((k_on + k_off) * (k_on + k_off + gamma))
    return mean, fano
