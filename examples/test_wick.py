"""
Test Wick's theorem with a simple example.
"""

from ccalc.operators import create_operator, OperatorString, OperatorExpression
from ccalc.summation import expectation_value
from ccalc.latex_parser import to_latex
from ccalc.wick import apply_wick

def test_simple_wick():
    """
    Test: <c†_i c_j c†_k c_l>
    
    Wick's theorem should give contractions.
    """
    print("Test: Wick's theorem for <c†_i c_j c†_k c_l>")
    print("="*60)
    
    # Create operators
    c_dag_i = create_operator('cdag', 'i', 'sigma')
    c_j = create_operator('c', 'j', 'sigma')
    c_dag_k = create_operator('cdag', 'k', 'sigma')
    c_l = create_operator('c', 'l', 'sigma')
    
    # Build operator string
    op_str = OperatorString([c_dag_i, c_j, c_dag_k, c_l])
    expr = OperatorExpression([op_str])
    
    # Expectation value
    ev = expectation_value(expr)
    
    print(f"\nOriginal: {ev}")
    print(f"LaTeX: {to_latex(ev)}")
    
    # Apply Wick
    print("\nApplying Wick's theorem...")
    wick_result = apply_wick(ev)
    
    print(f"\nWick result: {wick_result}")
    print(f"LaTeX: {to_latex(wick_result)}")
    print(f"Number of terms: {len(wick_result.expression.terms)}")
    
    # Expected: two contractions
    # <c†_i c_j> <c†_k c_l> and <c†_i c_l> <c†_k c_j>
    # with appropriate signs from anticommutation

def test_number_operator():
    """
    Test: <n_i n_j> = <c†_i c_i c†_j c_j>
    """
    print("\n\nTest: Wick's theorem for <n_i n_j>")
    print("="*60)
    
    # Create operators
    c_dag_i = create_operator('cdag', 'i', 'sigma')
    c_i = create_operator('c', 'i', 'sigma')
    c_dag_j = create_operator('cdag', 'j', 'sigma')
    c_j = create_operator('c', 'j', 'sigma')
    
    # Build n_i * n_j
    n_i = OperatorExpression([OperatorString([c_dag_i, c_i])])
    n_j = OperatorExpression([OperatorString([c_dag_j, c_j])])
    
    product = n_i.multiply(n_j)
    ev = expectation_value(product)
    
    print(f"\nOriginal: {ev}")
    
    # Apply Wick
    print("\nApplying Wick's theorem...")
    wick_result = apply_wick(ev)
    
    print(f"\nWick result: {wick_result}")
    print(f"LaTeX: {to_latex(wick_result)}")

if __name__ == "__main__":
    test_simple_wick()
    test_number_operator()
