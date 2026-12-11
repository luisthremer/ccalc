"""Parser edge cases and a seeded random round-trip parse_latex(to_latex(x))."""
import random
import unittest

from ccalc import OperatorString, create_operator, parse_latex
from ccalc.coefficients import Coefficient
from ccalc.operators import OperatorExpression


def parse_terms(text):
    return parse_latex(text).expression.terms


def signature(term):
    """Operator order, type and indices of a term as plain tuples."""
    return [(o.is_creation(), o.indices.site.name, o.indices.spin.name) for o in term.operators]


C = r"c^{\dag}_{a,s}"
D = r"c^{\dag}_{b,s}"


class GroupingTests(unittest.TestCase):
    def test_nested_parentheses_do_not_change_the_term(self):
        (term,) = parse_terms(r"((c^{\dag}_{i,s} c_{j,s}))")
        self.assertEqual(signature(term), [(True, "i", "s"), (False, "j", "s")])

    def test_distribution_over_a_nested_sum_keeps_operator_order(self):
        a, b = parse_terms(r"(c^{\dag}_{i,s} (c_{j,s} + c_{k,s}))")
        self.assertEqual(signature(a), [(True, "i", "s"), (False, "j", "s")])
        self.assertEqual(signature(b), [(True, "i", "s"), (False, "k", "s")])

    def test_hc_inside_nested_group_only_conjugates_its_own_group(self):
        terms = parse_terms(r"((c^{\dag}_{i,s} c_{j,s} + h.c.) + c^{\dag}_{k,s} c_{k,s})")
        self.assertEqual([signature(t) for t in terms], [
            [(True, "i", "s"), (False, "j", "s")],
            [(True, "j", "s"), (False, "i", "s")],  # (c^dag_i c_j)^dag = c^dag_j c_i
            [(True, "k", "s"), (False, "k", "s")],
        ])

    def test_left_right_and_text_hc_are_accepted(self):
        plain = [signature(t) for t in parse_terms(r"(c^{\dag}_{i,s} c_{j,s} + h.c.)")]
        for text in (r"\left( c^{\dag}_{i,s} c_{j,s} + h.c. \right)",
                     r"(c^{\dag}_{i,s} c_{j,s} + \text{h.c.})"):
            with self.subTest(text=text):
                self.assertEqual([signature(t) for t in parse_terms(text)], plain)

    def test_left_right_without_hc(self):
        (term,) = parse_terms(r"\left(c^{\dag}_{i,s} c_{j,s} \right)")
        self.assertEqual(len(term.operators), 2)


class ProductOfHcGroupsTests(unittest.TestCase):
    def test_signs_of_the_four_terms_of_two_minus_hc_groups(self):
        # (A - A^dag)(B - B^dag) = AB - A B^dag - A^dag B + A^dag B^dag
        terms = parse_terms(rf"({C} - h.c.)({D} - h.c.)")
        got = [(t.coefficient.numeric, signature(t)) for t in terms]
        self.assertEqual(got, [
            (1.0, [(True, "a", "s"), (True, "b", "s")]),
            (-1.0, [(True, "a", "s"), (False, "b", "s")]),
            (-1.0, [(False, "a", "s"), (True, "b", "s")]),
            (1.0, [(False, "a", "s"), (False, "b", "s")]),
        ])

    def test_imaginary_unit_gives_all_minus_signs(self):
        # (I A - h.c.) = I (A + A^dag), so the product is -(A + A^dag)(B + B^dag)
        terms = parse_terms(rf"(I {C} - h.c.)(I {D} - h.c.)")
        self.assertEqual([t.coefficient for t in terms], [Coefficient.from_value(-1)] * 4)

    def test_scalar_groups_multiply_symbols(self):
        terms = parse_terms(r"(A - h.c.)(B - h.c.)")
        self.assertEqual([t.coefficient.numeric for t in terms], [1.0, -1.0, -1.0, 1.0])
        self.assertTrue(all(t.coefficient.symbols == ("A", "B") for t in terms))


class CoefficientSyntaxTests(unittest.TestCase):
    def test_numeric_frac(self):
        (term,) = parse_terms(r"\frac{1}{2} c^{\dag}_{i,s} c_{j,s}")
        self.assertEqual(term.coefficient, Coefficient.from_value(0.5))

    def test_symbolic_frac_is_kept_as_one_symbol(self):
        (term,) = parse_terms(r"\frac{U}{2} c^{\dag}_{i,s} c_{j,s}")
        self.assertEqual(term.coefficient.symbols, (r"\frac{U}{2}",))
        self.assertEqual(len(term.operators), 2)


class FailLoudlyTests(unittest.TestCase):
    def test_bad_input_raises_value_error(self):
        for text in (r"c^{\dag}_{i,s} c_{j,s})",           # unbalanced )
                     r"c^{\dag}_{i,s} c_{j,s} + h.c.)",
                     r"(c^{\dag}_{i,s} c_{j,s} + h.c.",    # missing )
                     r"((c^{\dag}_{i,s} c_{j,s})",
                     r"c^{\dag}_{i,s} ??? c_{j,s}",        # unknown text must not be dropped
                     r"c^{\dag}_{i,s"):                    # unclosed brace
            with self.subTest(text=text):
                with self.assertRaises(ValueError):
                    parse_latex(text)


class RoundTripTests(unittest.TestCase):
    def test_random_expressions_survive_to_latex_and_back(self):
        rng = random.Random(0)
        coefficients = [1, -1, 2, "t", "-t", "I*t", "-I*U"]
        for n in range(60):
            terms = []
            for _ in range(rng.randint(1, 3)):
                ops = [create_operator(rng.choice(["c", "cdag"]), rng.choice("ijkl"),
                                       rng.choice(["s", "t"])) for _ in range(rng.randint(1, 4))]
                terms.append(OperatorString(ops, rng.choice(coefficients)))
            original = OperatorExpression(terms)
            latex = original.to_latex()
            with self.subTest(n=n, latex=latex):
                back = parse_latex(latex).expression.terms
                self.assertEqual([signature(t) for t in back], [signature(t) for t in terms])
                self.assertEqual([t.coefficient for t in back], [t.coefficient for t in terms])


if __name__ == "__main__":
    unittest.main()
