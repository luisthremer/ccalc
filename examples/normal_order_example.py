from ccalc.operators import create_operator, OperatorString, OperatorExpression
from ccalc.commutators import normal_order
from ccalc.simplify import simplify_expression_coefficients
from ccalc.summation import SumIndex, sum_over


def main():
    # Build c_{a,\sigma} c_{b,\sigma^\prime} c^{\dag}_{c,\tau} c^{\dag}_{d,\tau^\prime}
    c_a = create_operator('c', 'a', 'sigma')
    c_b = create_operator('c', 'b', "sigma'")
    cdag_c = create_operator('cdag', 'c', "tau")
    cdag_d = create_operator('cdag', 'd', "tau'")

    op_string = OperatorString([c_a, c_b, cdag_c, cdag_d])

    print("Original operator string:")
    print(f"  {op_string}")
    print()

    # Normal order and simplify coefficients
    normal_expr = normal_order(op_string)
    normal_expr = normal_expr.simplify()
    normal_expr = simplify_expression_coefficients(normal_expr)

    print("Normal ordered expression:")
    for idx, term in enumerate(normal_expr.terms, 1):
        print(f"  Term {idx}: {term}")
    print()

    print("LaTeX representation:")
    expr = OperatorExpression(normal_expr.terms)
    latex_str = expr.to_latex()
    print(f"  {latex_str}")
    print()

    sum_indices = [SumIndex('a', 1, 'N'), SumIndex('c', 1, 'N'), SumIndex('sigma'), SumIndex('tau')]

    # Demonstrate implicit summation over scalar terms
    scalar_terms = [term for term in normal_expr.terms if not term.operators]
    if scalar_terms:
        scalar_expr = OperatorExpression(scalar_terms)
        scalar_sum = sum_over(scalar_expr, sum_indices)
        scalar_result = scalar_sum.simplify_deltas()

        print("Scalar contribution summed over a,c:")
        if scalar_result.outside.terms:
            print("  Outside sums:")
            for term in scalar_result.outside.terms:
                print(f"    {term}")
        for indices, group_expr in scalar_result.groups:
            idx_desc = ', '.join(str(idx) for idx in indices)
            print(f"  Sum over {idx_desc}: {group_expr}")
        print(f"  LaTeX: {scalar_result.to_latex()}")
        print()

    # Demonstrate summation over full normal-ordered expression
    full_sum = sum_over(normal_expr, sum_indices)
    full_result = full_sum.simplify_deltas()

    print("Full expression summed over a,c:")
    if full_result.outside.terms:
        print("  Outside sums:")
        for term in full_result.outside.terms:
            print(f"    {term}")
    for indices, group_expr in full_result.groups:
        idx_desc = ', '.join(str(idx) for idx in indices)
        print(f"  Sum over {idx_desc}: {group_expr}")
    print(f"  LaTeX: {full_result.to_latex()}")
    print()


if __name__ == "__main__":
    main()
