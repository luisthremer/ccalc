"""
Interactive calculator for fermionic operators.
Use this to perform your own calculations!
"""

from ccalc.operators import create_operator, OperatorString, OperatorExpression
from ccalc.summation import sum_over, SumIndex, expectation_value, KroneckerDelta
from ccalc.latex_parser import parse_latex, to_latex
from ccalc.commutators import commutator, anticommutator, normal_order
from ccalc.wick import apply_wick, no_spin_flip, no_double_dagger


def main():
    """Interactive demo."""
    
    print("\n" + "="*70)
    print("  FERMIONIC OPERATOR CALCULATOR")
    print("  Strongly Correlated Electrons - Second Quantization")
    print("="*70 + "\n")
    
    # Example 1: Simple density-density correlation
    print("Example 1: Density-Density Correlation")
    print("-" * 70)
    print("Input:  ∑_{i,j} ∑_{σ,σ'} ⟨c†_{i,σ} c_{i,σ'} c†_{j,σ} c_{j,σ'}⟩")
    print()
    
    # Build manually for clarity
    i, j = 'i', 'j'
    s1, s2 = 'sigma', "sigma'"
    
    # Create operators
    c1 = create_operator('cdag', i, s1)
    c2 = create_operator('c', i, s2)
    c3 = create_operator('cdag', j, s1)
    c4 = create_operator('c', j, s2)
    
    # Build operator string
    ops = OperatorString([c1, c2, c3, c4])
    expr = OperatorExpression([ops])
    
    # Add summations and expectation value
    sum_indices = [SumIndex('i'), SumIndex('j'), SumIndex('sigma'), SumIndex("sigma'")]
    summed = expectation_value(expr, sum_indices)
    
    print(f"Parsed: {summed}")
    print(f"LaTeX:  {to_latex(summed)}")
    print()
    
    # Example 2: Kinetic term with h.c.
    print("\nExample 2: Kinetic Energy (Hopping) Term")
    print("-" * 70)
    print("Input: t ∑_{⟨i,j⟩,σ} (c†_{i,σ} c_{j,σ} + h.c.)")
    print()
    
    c_dag_i = create_operator('cdag', 'i', 'sigma')
    c_j = create_operator('c', 'j', 'sigma')
    
    hopping = OperatorString([c_dag_i, c_j])
    expr_hop = OperatorExpression([hopping])
    expr_hop_hc = expr_hop.add_hc()
    
    print(f"Without h.c.: {expr_hop}")
    print(f"With h.c.:    {expr_hop_hc}")
    print(f"LaTeX:        {expr_hop_hc.to_latex()}")
    print()
    
    # Example 3: Anticommutation relation
    print("\nExample 3: Fermionic Anticommutation")
    print("-" * 70)
    print("Fundamental relation: {c_i, c†_j} = δ_{i,j}")
    print()
    
    ci = create_operator('c', 'i', 'sigma')
    cdag_j = create_operator('cdag', 'j', 'sigma')
    
    A = OperatorExpression([OperatorString([ci])])
    B = OperatorExpression([OperatorString([cdag_j])])
    
    anticomm = anticommutator(A, B)
    print(f"{{c_{{i,σ}}, c†_{{j,σ}}}} = {anticomm}")
    print()
    
    # Example 4: Normal ordering demonstration
    print("\nExample 4: Normal Ordering")
    print("-" * 70)
    print("c_i c†_j must be reordered (creation operators to the left)")
    print()
    
    wrong_order = OperatorString([ci, cdag_j])
    print(f"Original (wrong order): {wrong_order}")
    
    normal = normal_order(wrong_order)
    print(f"Normal ordered:         {normal}")
    print("Explanation: c_i c†_j = δ_{i,j} - c†_j c_i")
    print()
    
    # Example 5: Product of number operators
    print("\nExample 5: Product of Number Operators")
    print("-" * 70)
    print("n_i n_j = (c†_i c_i)(c†_j c_j)")
    print()
    
    ni_ops = [create_operator('cdag', 'i', 'sigma'), create_operator('c', 'i', 'sigma')]
    nj_ops = [create_operator('cdag', 'j', 'sigma'), create_operator('c', 'j', 'sigma')]
    
    ni = OperatorExpression([OperatorString(ni_ops)])
    nj = OperatorExpression([OperatorString(nj_ops)])
    
    product = ni.multiply(nj)
    print(f"n_i = {ni}")
    print(f"n_j = {nj}")
    print(f"n_i n_j = {product}")
    print(f"Number of terms: {len(product.terms)}")
    print()
    
    # Example 6: LaTeX input/output workflow
    print("\nExample 6: LaTeX Input/Output Workflow")
    print("-" * 70)
    
    latex_examples = [
        r"c^\dagger_{i,\sigma} c_{j,\sigma}",
        r"\sum_{i} c^\dagger_{i,\sigma} c_{i,\sigma}",
        r"\langle c^\dagger_{i,\sigma} c_{j,\sigma} \rangle",
    ]
    
    for latex_in in latex_examples:
        expr = parse_latex(latex_in)
        latex_out = to_latex(expr)
        print(f"  Input:  {latex_in}")
        print(f"  Output: {latex_out}")
        print()
    
    print("="*70)
    print("Try it yourself!")
    print("="*70)
    print("""
Usage examples:

# Create operators
from ccalc.operators import create_operator
c = create_operator('c', 'i', 'sigma')
cdag = create_operator('cdag', 'i', 'sigma')

# Parse LaTeX
from ccalc.latex_parser import parse_latex
expr = parse_latex(r"\\sum_{{i}} c^\\dagger_{{i,\\sigma}} c_{{i,\\sigma}}")

# Apply operations
from ccalc.commutators import normal_order
result = normal_order(operator_string)

# Output to LaTeX
from ccalc.latex_parser import to_latex
latex = to_latex(expression)
""")
    print()


if __name__ == "__main__":
    main()
