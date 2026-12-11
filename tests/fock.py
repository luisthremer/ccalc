"""Tiny pure-Python Fock space, used as ground truth for the symbolic algebra.

A basis state is a tuple of occupations (0/1) per mode. A vector is a dict
{state: amplitude}. Fermionic sign of c_m / c^dagger_m: (-1)^(number of occupied
modes with index < m).
"""
import re
from itertools import product


def apply_op(vec, mode, creation):
    out = {}
    for state, amp in vec.items():
        if state[mode] == (1 if creation else 0):
            continue
        sign = -1 if sum(state[:mode]) % 2 else 1
        new = list(state)
        new[mode] = 1 if creation else 0
        new = tuple(new)
        out[new] = out.get(new, 0.0) + sign * amp
    return out


def add_scaled(total, vec, factor):
    for state, amp in vec.items():
        total[state] = total.get(state, 0.0) + factor * amp


def apply_string(vec, ops):
    """ops = [(mode, is_creation), ...] written left to right; rightmost acts first."""
    for mode, creation in reversed(ops):
        vec = apply_op(vec, mode, creation)
    return vec


def basis(n_modes):
    return list(product((0, 1), repeat=n_modes))


def clean(vec):
    return {s: a for s, a in vec.items() if abs(a) > 1e-12}


DELTA = re.compile(r"^\\delta_\{([^,]+),([^}]+)\}$")
EXPECT_OP = re.compile(r"c(\^\{\\dag\})?_\{([^,]+),([^}]+)\}")


def eval_coefficient(coeff, assign, occ=None):
    """Value of a Coefficient made of deltas (and, if occ is given, <c^dag_x c_y> = delta_xy n_x).

    assign maps an index name to an integer; the mode of an operator is
    2 * assign[site] + assign[spin]. Any other symbol raises, so a new kind of
    factor cannot be silently treated as 1.
    """
    value = coeff.numeric
    for sym in coeff.symbols:
        m = DELTA.match(sym)
        if m:
            value *= 1.0 if assign[m.group(1)] == assign[m.group(2)] else 0.0
            continue
        if occ is not None and sym.startswith("\\langle"):
            left, right = EXPECT_OP.findall(sym)
            (cd1, site1, spin1), (cd2, site2, spin2) = left, right
            assert cd1 and not cd2, f"unexpected contraction {sym}"
            mode1 = 2 * assign[site1] + assign[spin1]
            mode2 = 2 * assign[site2] + assign[spin2]
            value *= occ[mode1] if mode1 == mode2 else 0.0
            continue
        raise AssertionError(f"unknown symbol in coefficient: {sym}")
    return value
