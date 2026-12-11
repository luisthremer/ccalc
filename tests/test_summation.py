"""Sums, Kronecker deltas, forbidden deltas, sum factoring, ALF output, one pipeline golden."""
import unittest

from ccalc import (OperatorString, SummedExpression, SumIndex, create_operator, parse_latex)
from ccalc.commutators import normal_order_expression
from ccalc.operators import OperatorExpression
from ccalc.summation import SummationResult, factor_sums, translate_to_ALF
from ccalc.wick import apply_wick, remove_forbidden_deltas


def op(kind, site, spin="s"):
    return create_operator(kind, site, spin)


def expr(*terms):
    return OperatorExpression(list(terms))


class SimplifyDeltaTests(unittest.TestCase):
    def test_delta_collapses_sum_and_renames_index(self):
        # sum_i delta_{i,j} c^dag_i c_k = c^dag_j c_k
        e = expr(OperatorString([op("cdag", "i"), op("c", "k")], r"\delta_{i,j}"))
        r = SummedExpression(e, [SumIndex("i", 1, "N")]).simplify_deltas()
        self.assertEqual(r.groups, [])
        (term,) = r.outside.terms
        self.assertEqual([o.indices.site.name for o in term.operators], ["j", "k"])
        self.assertEqual(term.coefficient.symbols, ())
        self.assertEqual(term.coefficient.numeric, 1.0)

    def test_independent_term_gains_symbolic_range_factor(self):
        e = expr(OperatorString([op("cdag", "k"), op("c", "l")], "t"))
        r = SummedExpression(e, [SumIndex("i", 1, "N")]).simplify_deltas()
        (term,) = r.outside.terms
        self.assertEqual(sorted(term.coefficient.symbols), ["N", "t"])
        self.assertEqual(term.coefficient.numeric, 1.0)

    def test_independent_term_gains_numeric_range_factor(self):
        e = expr(OperatorString([op("cdag", "k"), op("c", "l")], "t"))
        r = SummedExpression(e, [SumIndex("i", 1, 4)]).simplify_deltas()
        (term,) = r.outside.terms
        self.assertEqual(term.coefficient.numeric, 4.0)
        self.assertEqual(term.coefficient.symbols, ("t",))

    def test_dependent_term_keeps_its_sum(self):
        e = expr(OperatorString([op("cdag", "i"), op("c", "k")], "t"))
        r = SummedExpression(e, [SumIndex("i", 1, "N")]).simplify_deltas()
        self.assertEqual(r.outside.terms, [])
        ((indices, body),) = r.groups
        self.assertEqual([i.name for i in indices], ["i"])
        self.assertEqual(len(body.terms), 1)

    def test_range_factor_values(self):
        self.assertEqual(SumIndex("i", 1, 4).range_factor(), 4)
        self.assertEqual(SumIndex("i", 0, 3).range_factor(), 4)
        self.assertEqual(SumIndex("i", 1, "N").range_factor(), "N")
        self.assertIsNone(SumIndex("i").range_factor())


class ForbiddenDeltaTests(unittest.TestCase):
    def removed(self, coeff):
        e = expr(OperatorString([op("cdag", "i")], coeff), OperatorString([op("c", "k")], 2))
        out = remove_forbidden_deltas(SummedExpression(e, []), [(r"\tau", "0")])
        return out.expression.terms

    def test_plain_mirrored_and_squared_forms_are_dropped(self):
        for coeff in (r"\delta_{\tau,0}", r"\delta_{0,\tau}", r"\delta_{\tau,0}^2",
                      r"\delta_{\tau,0}*\delta_{0,\tau}"):
            with self.subTest(coeff=coeff):
                (kept,) = self.removed(coeff)
                self.assertEqual(kept.coefficient.numeric, 2.0)

    def test_other_deltas_survive(self):
        self.assertEqual(len(self.removed(r"\delta_{a,b}")), 2)


class FactorSumsTests(unittest.TestCase):
    def test_equal_prefixes_are_merged_and_different_ones_are_not(self):
        e1 = expr(OperatorString([op("cdag", "i"), op("c", "k")], "a"))
        e2 = expr(OperatorString([op("cdag", "k"), op("c", "i")], "b"))
        e3 = expr(OperatorString([op("cdag", "j"), op("c", "k")], "d"))
        res = SummationResult(expr(), [([SumIndex("i")], e1), ([SumIndex("i")], e2),
                                       ([SumIndex("j")], e3)])
        merged = factor_sums(res)
        self.assertEqual([len(b.terms) for _, b in merged.groups], [2, 1])
        self.assertEqual([[i.name for i in idx] for idx, _ in merged.groups], [["i"], ["j"]])


class ALFTests(unittest.TestCase):
    # Golden strings record the current convention; <c^dag_i c_j> maps to \gtt(j,i,s).
    def test_equal_time(self):
        self.assertEqual(translate_to_ALF(r"\langle\,c^{\dag}_{i,s}\,c_{j,s}\,\rangle"),
                         r"\gtt(j,i,s)")

    def test_time_zero_on_annihilator(self):
        self.assertEqual(
            translate_to_ALF(r"\langle\,c^{\dag}_{i,s}(\tau)\,c_{j,s}(0)\,\rangle"),
            r"\g0t(j,i,s)")

    def test_text_without_correlator_is_unchanged(self):
        self.assertEqual(translate_to_ALF(r"t\,c^{\dag}_{i,s}"), r"t\,c^{\dag}_{i,s}")


class PipelineGolden(unittest.TestCase):
    def test_sum_c_cdag_becomes_one_minus_sum_cdag_c(self):
        # sum_i c_{i,s} c^dag_{j,s} = 1 - sum_i c^dag_{j,s} c_{i,s}
        parsed = parse_latex(r"\sum_{i=1}^{N} c_{i,s} c^{\dag}_{j,s}")
        ordered = normal_order_expression(parsed.expression)
        result = parsed.with_expression(ordered).simplify_deltas()
        (const,) = result.outside.terms
        self.assertEqual((const.operators, const.coefficient.numeric, const.coefficient.symbols),
                         ([], 1.0, ()))
        ((indices, body),) = result.groups
        self.assertEqual([i.name for i in indices], ["i"])
        self.assertEqual(result.to_latex(), r"1 -\sum_{i=1}^{N}\,c^{\dag}_{j,s}\,c_{i,s}")

    def test_four_operator_normal_order_with_sum_and_coincidence_delta(self):
        # sum_i c_{i,s} c^dag_{i,s} c_{j,t} c^dag_{j,t} = sum_i (1 - n_{i,s})(1 - n_{j,t}).
        # Expanded with explicit coincidence term delta_{s,t} n_j for i = j, s = t
        # (there c^dag c^dag c c vanishes). Checked by hand; no Wick step, so it does not
        # depend on known issue 11.
        parsed = parse_latex(r"\sum_{i=1}^{N} c_{i,s} c^{\dag}_{i,s} c_{j,t} c^{\dag}_{j,t}")
        result = parsed.with_expression(normal_order_expression(parsed.expression)).simplify_deltas()
        self.assertEqual(
            result.to_latex(),
            r"N - N\,c^{\dag}_{j,t}\,c_{j,t} + \delta_{s,t}\,c^{\dag}_{j,s}\,c_{j,t} "
            r"-\sum_{i=1}^{N}\,c^{\dag}_{i,s}\,c_{i,s} "
            r"- \sum_{i=1}^{N}\,c^{\dag}_{i,s}\,c^{\dag}_{j,t}\,c_{i,s}\,c_{j,t}")

    def test_wick_on_a_summed_two_operator_expectation(self):
        parsed = parse_latex(r"\sum_{i=1}^{N} c^{\dag}_{i,s} c_{j,s}")
        expectation = SummedExpression(parsed.expression, parsed.sum_indices, is_expectation=True)
        self.assertEqual(apply_wick(expectation).simplify_deltas().to_latex(),
                         r"\sum_{i=1}^{N}\,\langle\,c^{\dag}_{i,s}\,c_{j,s}\,\rangle")


if __name__ == "__main__":
    unittest.main()
