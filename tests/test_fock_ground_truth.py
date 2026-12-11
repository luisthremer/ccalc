"""Compare the symbolic algebra with explicit Fock-space calculations.

If one of these fails it is a real physics bug (wrong sign, dropped factor or wrong delta).
"""
import random
import unittest
from itertools import product

from ccalc import OperatorString, create_operator, expectation_value, apply_wick
from ccalc.commutators import normal_order
from ccalc.operators import OperatorExpression

import fock

SITES = ("a", "b", "c", "d")
SPINS = ("s", "t", "u", "v")
N_SITES, N_SPINS = 2, 2
N_MODES = N_SITES * N_SPINS
PATTERNS = list(product((False, True), repeat=4))  # True = creation, left to right


def build_string(pattern):
    return OperatorString([
        create_operator("cdag" if cre else "c", SITES[k], SPINS[k]) for k, cre in enumerate(pattern)
    ])


def mode_list(operators, assign):
    return [(2 * assign[op.indices.site.name] + assign[op.indices.spin.name], op.is_creation())
            for op in operators]


def all_assignments(rng, count):
    names = SITES + SPINS
    full = [dict(zip(names, vals)) for vals in product(range(N_SITES), repeat=len(names))]
    return rng.sample(full, count)


class NormalOrderGroundTruth(unittest.TestCase):
    def test_normal_order_equals_original_string_on_every_basis_state(self):
        rng = random.Random(0)
        for pattern in PATTERNS:
            original = build_string(pattern)
            ordered = normal_order(original)
            for assign in all_assignments(rng, 24):
                for state in fock.basis(N_MODES):
                    expected = fock.clean(
                        fock.apply_string({state: 1.0}, mode_list(original.operators, assign)))
                    got = {}
                    for term in ordered.terms:
                        weight = fock.eval_coefficient(term.coefficient, assign)
                        if weight:
                            fock.add_scaled(got, fock.apply_string(
                                {state: 1.0}, mode_list(term.operators, assign)), weight)
                    self.assertEqual(fock.clean(got), expected, (pattern, assign, state))

    def test_normal_ordered_terms_have_creators_left(self):
        for pattern in PATTERNS:
            for term in normal_order(build_string(pattern)).terms:
                flags = [op.is_creation() for op in term.operators]
                self.assertEqual(flags, sorted(flags, reverse=True), pattern)


class WickGroundTruth(unittest.TestCase):
    # Known bug #11: WickTheorem._pairing_sign counts every crossing from both pairs, so
    # crossing contractions always get sign +. Remove the decorator in the fix/ PR.
    @unittest.expectedFailure
    def test_wick_equals_direct_expectation_on_occupation_states(self):
        for pattern in PATTERNS:
            original = build_string(pattern)
            result = apply_wick(expectation_value(OperatorExpression([original])))
            for assign in all_assignments(random.Random(1), 256):
                for occ in fock.basis(N_MODES):
                    direct = fock.apply_string({occ: 1.0}, mode_list(original.operators, assign))
                    expected = direct.get(occ, 0.0)
                    got = sum(fock.eval_coefficient(t.coefficient, assign, occ)
                              for t in result.expression.terms)
                    self.assertAlmostEqual(got, expected, msg=f"{pattern} {assign} {occ}")


if __name__ == "__main__":
    unittest.main()
