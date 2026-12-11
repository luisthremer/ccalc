from ccalc.operators import (
    FermionOperator,
    OperatorString,
    OperatorExpression,
    OperatorIndices,
    Index,
    OpType,
)
from ccalc.commutators import Anticommutator, normal_order
from ccalc.simplify import simplify_expression_coefficients
from ccalc.summation import SumIndex, sum_over

INPUT_LATEX = r"""\begin{equation}\braket{j_{l,m}(\tau) j_{n,o}(0)} = \frac{i}{2} U \sum_{\sigma,\sigma'} \braket{\{\sum_{\sigma''}c^{\dag}_{m,\sigma''}(\tau)c_{m,\sigma''}(\tau), Z_{l,m} c^{\dag}_{l,\sigma}(\tau) c_{m,\sigma}(\tau) - \text{h.c.}\} \{\sum_{\sigma'''}c^{\dag}_{n,\sigma'''}(0)c_{n,\sigma'''}(0), Z_{n,o} c^{\dag}_{n,\sigma'}(0) c_{o,\sigma'}(0) - \text{h.c.}\}}\end{equation}"""


def create_operator_with_time(op_type: str, site: str, spin: str, time_label: str) -> FermionOperator:
    op_type_enum = OpType.CREATION if op_type in {"cdag", "c†", "c^dag"} else OpType.ANNIHILATION
    indices = OperatorIndices(
        site=Index(site),
        spin=Index(spin),
        time=Index(time_label)
    )
    return FermionOperator(op_type_enum, indices)


def density_operator(site: str, time_label: str, spin_symbol: str) -> OperatorExpression:
    term = OperatorString([
        create_operator_with_time("cdag", site, spin_symbol, time_label),
        create_operator_with_time("c", site, spin_symbol, time_label),
    ])
    return OperatorExpression([term])


def hopping_term(site_left: str, site_right: str, spin_symbol: str, time_label: str, coefficient: str) -> OperatorExpression:
    forward = OperatorString([
        create_operator_with_time("cdag", site_left, spin_symbol, time_label),
        create_operator_with_time("c", site_right, spin_symbol, time_label),
    ], coefficient)
    backward = forward.dagger().multiply_coefficient(-1)
    return OperatorExpression([forward, backward])


def normal_order_expression(expr: OperatorExpression) -> OperatorExpression:
    ordered_terms = []
    for term in expr.terms:
        ordered = normal_order(term)
        ordered_terms.extend(ordered.terms)
    combined = OperatorExpression(ordered_terms)
    combined = combined.simplify()
    combined = simplify_expression_coefficients(combined)
    return combined


def main():
    print("Input LaTeX expression:")
    print(INPUT_LATEX)
    print()

    # Build components for the current operators
    density_m = density_operator("m", "tau", "sigma''")
    hopping_lm = hopping_term("l", "m", "sigma", "tau", "Z_{l,m}")

    density_n = density_operator("n", "0", "sigma'''")
    hopping_no = hopping_term("n", "o", "sigma'", "0", "Z_{n,o}")

    left_factor = Anticommutator(density_m, hopping_lm).evaluate()
    right_factor = Anticommutator(density_n, hopping_no).evaluate()

    combined_expr = left_factor.multiply(right_factor)

    # Apply overall prefactor (i/2) U
    prefactor = "0.5*i*U"
    combined_expr = OperatorExpression([
        term.multiply_coefficient(prefactor) for term in combined_expr.terms
    ])
    combined_expr = combined_expr.simplify()
    combined_expr = simplify_expression_coefficients(combined_expr)

    print("Operator product before normal ordering:")
    for idx, term in enumerate(combined_expr.terms, 1):
        print(f"  Term {idx}: {term}")
    print()

    ordered_expr = normal_order_expression(combined_expr)

    print("Normal ordered expression:")
    for idx, term in enumerate(ordered_expr.terms, 1):
        print(f"  Term {idx}: {term}")
    print()

    # Sum over spin indices
    sum_indices = [
        SumIndex("sigma", 0, 1),
        SumIndex("sigma'", 0, 1),
        SumIndex("sigma''", 0, 1),
        SumIndex("sigma'''", 0, 1),
    ]

    summed = sum_over(ordered_expr, sum_indices)
    sum_result = summed.simplify_deltas()

    print("Summation structure:")
    if sum_result.outside.terms:
        print("  Outside sums:")
        for term in sum_result.outside.terms:
            print(f"    {term}")
    for indices, group_expr in sum_result.groups:
        idx_desc = ', '.join(str(idx) for idx in indices)
        print(f"  Sum over {idx_desc}: {group_expr}")
    print()

    print("LaTeX output:")
    print(f"  {sum_result.to_latex()}")


if __name__ == "__main__":
    main()
