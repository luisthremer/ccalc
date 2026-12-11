from ccalc.operators import (
    FermionOperator, OperatorString, OperatorExpression, OpType, Index, OperatorIndices, create_operator
)
from ccalc.summation import SummedExpression, SumIndex, factor_sums, format_factored_latex, translate_to_ALF
from ccalc.wick import (
    apply_wick,
    inverse_normal_order_correlators,
    remove_forbidden_deltas,
)
from ccalc.simplify import simplify_expression_coefficients

# Define forbidden equalities (same as before)
FORBIDDEN_EQUALITIES = [
    ("\\tau", "0"),
    ("i", "j"),
    ("j", "l"),
]

def build_expression():
    """
    Build the operator expression directly in Python, without LaTeX parsing.
    This replicates the structure of the LaTeX input from simple_sum_normal_order.py.
    """

    # Create indices
    i = Index('i')
    j = Index('j')
    l = Index('l')
    m = Index('m')
    n = Index('n')
    o = Index('o')
    sigma = Index('\\sigma')
    sigma_p = Index("\\sigma'")
    sigma_pp = Index("\\sigma^\\pprime")
    sigma_ppp = Index("\\sigma^\\ppprime")
    tau = Index('\\tau')
    zero = Index('0')

    # Create operators
    # For simplicity, let's build a smaller example: sum over i,j,sigma of <c†_i,σ c_j,σ>
    # But to match the original, it's more complex. For demo, use a basic one.

    # Example: sum_{i,j} sum_{σ} < c†_{i,σ} c_{j,σ} >

    op1 = create_operator('cdag', 'i', '\\sigma')  # c†_{i,σ}
    op2 = create_operator('c', 'j', '\\sigma')     # c_{j,σ}

    op_string = OperatorString([op1, op2])
    expr = OperatorExpression([op_string])

    sum_indices = [
        SumIndex('i', 1, 'N'),
        SumIndex('j', 1, 'N'),
        SumIndex('\\sigma', 0, 1),
    ]

    return SummedExpression(expr, sum_indices, is_expectation=True)

def main():
    # Build the expression directly
    summed_expr = build_expression()

    # Apply the same pipeline as simple_sum_normal_order.py
    wick_result = apply_wick(summed_expr)
    reordered = inverse_normal_order_correlators(wick_result)
    cleaned = remove_forbidden_deltas(reordered, FORBIDDEN_EQUALITIES)
    simplified = cleaned.simplify_deltas()
    factored = factor_sums(simplified)
    result_str = format_factored_latex(factored)
    result_str = translate_to_ALF(result_str)
    print(result_str)
    return result_str

if __name__ == "__main__":
    main()