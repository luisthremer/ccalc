"""Assertions ported from examples/test_basic.py (the example script stays runnable)."""
import unittest

from ccalc import parse_latex
from ccalc.commutators import anticommutator, commutator, normal_order
from ccalc.operators import OperatorExpression, OperatorString, create_operator
from ccalc.summation import SumIndex, expectation_value, sum_over


class BasicPortedTests(unittest.TestCase):
    def setUp(self):
        self.c_i = create_operator("c", "i", "sigma")
        self.cd_i = create_operator("cdag", "i", "sigma")
        self.c_j = create_operator("c", "j", "sigma")
        self.cd_j = create_operator("cdag", "j", "sigma")

    def test_operator_creation(self):
        self.assertTrue(self.c_i.is_annihilation())
        self.assertTrue(self.cd_i.is_creation())

    def test_hermitian_conjugate(self):
        d = self.c_i.dagger()
        self.assertTrue(d.is_creation())
        self.assertTrue(d.dagger().is_annihilation())

    def test_operator_string_dagger_keeps_length(self):
        n = OperatorString([self.cd_i, self.c_i])
        self.assertEqual(len(n), 2)
        self.assertEqual(len(n.dagger()), 2)

    def test_add_hc_doubles_terms(self):
        expr = OperatorExpression([OperatorString([self.cd_i, self.c_j])])
        self.assertEqual(len(expr.add_hc().terms), 2)

    def test_latex_parsing(self):
        expr = parse_latex(r"c^\dagger_{i,\sigma} c_{j,\sigma}")
        self.assertEqual(len(expr.expression.terms), 1)
        self.assertEqual(len(expr.expression.terms[0].operators), 2)

    def test_latex_roundtrip_types(self):
        expr = OperatorExpression([OperatorString([self.cd_i, self.c_j])])
        latex = expr.to_latex()
        self.assertIn("c^{\\dag}", latex)
        back = parse_latex(latex).expression.terms[0]
        self.assertTrue(back.operators[0].is_creation())
        self.assertTrue(back.operators[1].is_annihilation())

    def test_normal_order_yields_terms(self):
        self.assertGreaterEqual(len(normal_order(OperatorString([self.c_i, self.cd_j])).terms), 1)

    def test_commutator_and_anticommutator_term_counts(self):
        A = OperatorExpression([OperatorString([self.c_i])])
        B = OperatorExpression([OperatorString([self.cd_j])])
        self.assertEqual(len(commutator(A, B).terms), 2)
        self.assertEqual(len(anticommutator(A, B).terms), 2)

    def test_expectation_value_flag(self):
        expr = OperatorExpression([OperatorString([self.cd_i, self.c_j])])
        self.assertTrue(expectation_value(expr).is_expectation)

    def test_product_concatenates_operators(self):
        n_i = OperatorExpression([OperatorString([self.cd_i, self.c_i])])
        n_j = OperatorExpression([OperatorString([self.cd_j, self.c_j])])
        prod = n_i.multiply(n_j)
        self.assertEqual(len(prod.terms), 1)
        self.assertEqual(len(prod.terms[0].operators), 4)

    def test_sum_over_records_index(self):
        expr = OperatorExpression([OperatorString([self.cd_i, self.c_i])])
        summed = sum_over(expr, [SumIndex("i")])
        self.assertEqual([s.name for s in summed.sum_indices], ["i"])


if __name__ == "__main__":
    unittest.main()
