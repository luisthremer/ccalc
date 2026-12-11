"""Regression tests for the bugs found in the 2026-12 review. Run: python -m unittest discover -s tests"""
import unittest

from ccalc import Index, OperatorIndices, OperatorString, create_operator, parse_latex
from ccalc.coefficients import Coefficient


class IndexTests(unittest.TestCase):
    def test_operator_indices_compare_spin(self):
        up = OperatorIndices(Index("i"), Index("u"))
        down = OperatorIndices(Index("i"), Index("d"))
        self.assertNotEqual(up, down)

    def test_index_is_hashable(self):
        self.assertEqual(len({Index("i"), Index("i")}), 1)


class CoefficientTests(unittest.TestCase):
    def test_dagger_conjugates_imaginary_unit(self):
        term = OperatorString([create_operator("cdag", "i", "s")], "I*t")
        self.assertEqual(term.dagger().coefficient, Coefficient.from_value("-I*t"))

    def test_i_squared_is_minus_one(self):
        self.assertEqual(Coefficient.from_value("I*I"), Coefficient.from_value(-1))


class DeltaTests(unittest.TestCase):
    def test_delta_is_idempotent_and_symmetric(self):
        merged = Coefficient.from_value(r"\delta_{a,b}*\delta_{b,a}*\delta_{a,b}")
        self.assertEqual(merged, Coefficient.from_value(r"\delta_{a,b}"))

    def test_squared_delta_with_primes_is_recognized(self):
        merged = Coefficient.from_value(r"\delta_{s^\prime,t}*\delta_{t,s^\prime}")
        self.assertEqual(merged.symbols, (r"\delta_{s^\prime,t}",))
        self.assertEqual(Coefficient.from_value("N^2*N").symbols, ("N^3",))


class ParserTests(unittest.TestCase):
    def terms(self, latex):
        return parse_latex(latex).expression.terms

    def test_spaces_separate_symbols(self):
        (term,) = self.terms(r"-I t Z_{i,j} c^{\dagger}_{i,s} c_{j,s}")
        self.assertEqual(term.coefficient, Coefficient.from_value("-I*t*Z_{i,j}"))

    def test_minus_is_a_term_separator(self):
        a, b = self.terms(r"c^{\dagger}_{i,s} c_{j,s} - c^{\dagger}_{j,s} c_{i,s}")
        self.assertEqual(b.coefficient, Coefficient.from_value(-1))

    def test_minus_hc_subtracts_the_conjugate(self):
        a, b = self.terms(r"(I c^{\dagger}_{i,s} c_{j,s} - h.c.)")
        self.assertEqual(a.coefficient, Coefficient.from_value("I"))
        self.assertEqual(b.coefficient, Coefficient.from_value("I"))  # -(−I) = +I

    def test_plus_inside_braces_is_not_a_separator(self):
        (term,) = self.terms(r"c^{\dagger}_{i+a_x,s} c_{i,s}")
        self.assertEqual(len(term.operators), 2)
        self.assertEqual(term.operators[0].indices.site.name, "i+a_x")

    def test_trailing_coefficient_is_not_dropped(self):
        (term,) = self.terms(r"c^{\dagger}_{i,s} c_{j,s} Z")
        self.assertEqual(term.coefficient, Coefficient.from_value("Z"))

    def test_output_latex_parses_back(self):
        # to_latex writes c^{\dag}; the parser must read its own output.
        (term,) = self.terms(r"c^{\dag}_{i,s} c_{j,s}")
        self.assertEqual([op.is_creation() for op in term.operators], [True, False])

    def test_malformed_operator_raises(self):
        with self.assertRaises(ValueError):
            parse_latex(r"c_{i} c_{j,s}")

    def test_unparseable_text_raises(self):
        with self.assertRaises(ValueError):
            parse_latex(r"c^{\dagger}_{i,s} \foo{x}")


if __name__ == "__main__":
    unittest.main()
