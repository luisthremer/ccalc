"""
Example usage of the fermionic operator framework.
Demonstrates how to use the system for many-body physics calculations.
"""

from ccalc.operators import create_operator, OperatorString, OperatorExpression
from ccalc.summation import SummedExpression, SumIndex, expectation_value, sum_over
from ccalc.latex_parser import parse_latex, to_latex
from ccalc.commutators import commutator, anticommutator, normal_order
from ccalc.wick import apply_wick, no_spin_flip


def example1_basic_operators():
    """Create basic fermionic operators."""
    print("=" * 60)
    print("Example 1: Basic Operators")
    print("=" * 60)
    
    # Create operators
    c_i_up = create_operator('c', 'i', 'sigma', spin_val='↑')
    c_dag_i_up = create_operator('cdag', 'i', 'sigma', spin_val='↑')
    
    print(f"Annihilation operator: {c_i_up}")
    print(f"Creation operator: {c_dag_i_up}")
    
    # Create operator string (product)
    n_i = OperatorString([c_dag_i_up, c_i_up])
    print(f"Number operator n_i = c†_i c_i: {n_i}")
    
    # Hermitian conjugate
    print(f"Hermitian conjugate: {n_i.dagger()}")
    print()


def example2_latex_parsing():
    """Parse LaTeX expressions."""
    print("=" * 60)
    print("Example 2: LaTeX Parsing")
    print("=" * 60)
    
    # Simple operator product
    latex1 = r"c^\dagger_{i,\sigma} c_{j,\sigma}"
    expr1 = parse_latex(latex1)
    print(f"Input:  {latex1}")
    print(f"Parsed: {expr1}")
    print(f"LaTeX:  {to_latex(expr1)}")
    print()
    
    # With summation
    latex2 = r"\sum_{i,j} c^\dagger_{i,\sigma} c_{j,\sigma}"
    expr2 = parse_latex(latex2)
    print(f"Input:  {latex2}")
    print(f"Parsed: {expr2}")
    print()
    
    # With expectation value
    latex3 = r"\langle c^\dagger_{i,\sigma} c_{j,\sigma} \rangle"
    expr3 = parse_latex(latex3)
    print(f"Input:  {latex3}")
    print(f"Parsed: {expr3}")
    print()


def example3_hermitian_conjugate():
    """Demonstrate hermitian conjugate and h.c. notation."""
    print("=" * 60)
    print("Example 3: Hermitian Conjugate")
    print("=" * 60)
    
    # Create hopping term
    c_dag_i = create_operator('cdag', 'i', 'sigma')
    c_j = create_operator('c', 'j', 'sigma')
    hopping = OperatorString([c_dag_i, c_j])
    
    expr = OperatorExpression([hopping])
    print(f"Original: {expr}")
    print(f"With h.c.: {expr.add_hc()}")
    print()


def example4_products():
    """Multiply operator expressions."""
    print("=" * 60)
    print("Example 4: Products of Expressions")
    print("=" * 60)
    
    # (c†c + h.c.) * (c†c + h.c.)
    c_dag = create_operator('cdag', 'i', 'sigma')
    c = create_operator('c', 'i', 'sigma')
    
    term1 = OperatorString([c_dag, c])
    expr1 = OperatorExpression([term1])
    expr1_with_hc = expr1.add_hc()
    
    print(f"A = {expr1_with_hc}")
    
    # Multiply with itself
    product = expr1_with_hc.multiply(expr1_with_hc)
    print(f"A * A has {len(product.terms)} terms:")
    for i, term in enumerate(product.terms):
        print(f"  Term {i+1}: {term}")
    print()


def example5_commutators():
    """Calculate commutators."""
    print("=" * 60)
    print("Example 5: Commutators")
    print("=" * 60)
    
    # Create operators
    c_i = create_operator('c', 'i', 'sigma')
    c_dag_j = create_operator('cdag', 'j', 'sigma')
    
    A = OperatorExpression([OperatorString([c_i])])
    B = OperatorExpression([OperatorString([c_dag_j])])
    
    # Commutator [c_i, c†_j]
    comm = commutator(A, B)
    print(f"[c_i, c†_j] = {comm}")
    
    # Anticommutator {c_i, c†_j}
    anticomm = anticommutator(A, B)
    print(f"{{c_i, c†_j}} = {anticomm}")
    print()


def example6_normal_ordering():
    """Demonstrate normal ordering."""
    print("=" * 60)
    print("Example 6: Normal Ordering")
    print("=" * 60)
    
    # Create c_i c†_j (wrong order - annihilation before creation)
    c_i = create_operator('c', 'i', 'sigma')
    c_dag_j = create_operator('cdag', 'j', 'sigma')
    
    op_string = OperatorString([c_i, c_dag_j])
    print(f"Original: {op_string}")
    
    # Normal order
    normal = normal_order(op_string)
    print(f"Normal ordered: {normal}")
    print("(This uses anticommutation: c_i c†_j = δ_ij - c†_j c_i)")
    print()


def example7_summed_expressions():
    """Work with summed expressions."""
    print("=" * 60)
    print("Example 7: Summed Expressions")
    print("=" * 60)
    
    # Create ∑_i c†_i c_i
    c_dag = create_operator('cdag', 'i', 'sigma')
    c = create_operator('c', 'i', 'sigma')
    
    expr = OperatorExpression([OperatorString([c_dag, c])])
    summed = sum_over(expr, [SumIndex('i')])
    
    print(f"Number operator: {summed}")
    print(f"LaTeX: {to_latex(summed)}")
    print()


def example8_latex_workflow():
    """Complete workflow: LaTeX input to LaTeX output."""
    print("=" * 60)
    print("Example 8: Complete LaTeX Workflow")
    print("=" * 60)
    
    # Input expression
    latex_input = r"\sum_{i,j}\sum_{\sigma} \langle c^\dagger_{i,\sigma} c_{j,\sigma} \rangle"
    
    print(f"LaTeX Input:")
    print(f"  {latex_input}")
    print()
    
    # Parse
    expr = parse_latex(latex_input)
    print(f"Parsed expression:")
    print(f"  {expr}")
    print()
    
    # Convert back to LaTeX
    latex_output = to_latex(expr)
    print(f"LaTeX Output:")
    print(f"  {latex_output}")
    print()


def main():
    """Run all examples."""
    print("\n")
    print("╔" + "=" * 58 + "╗")
    print("║" + " " * 10 + "FERMIONIC OPERATOR FRAMEWORK" + " " * 20 + "║")
    print("║" + " " * 8 + "Many-Body Physics Calculations" + " " * 19 + "║")
    print("╚" + "=" * 58 + "╝")
    print("\n")
    
    example1_basic_operators()
    example2_latex_parsing()
    example3_hermitian_conjugate()
    example4_products()
    example5_commutators()
    example6_normal_ordering()
    example7_summed_expressions()
    example8_latex_workflow()
    
    print("=" * 60)
    print("Examples completed!")
    print("=" * 60)


if __name__ == "__main__":
    main()
