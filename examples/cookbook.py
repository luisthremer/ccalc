"""
Cookbook: Common calculations in many-body physics
Typical use cases for strongly correlated electrons
"""

from ccalc.operators import create_operator, OperatorString, OperatorExpression
from ccalc.summation import sum_over, SumIndex, expectation_value
from ccalc.latex_parser import parse_latex, to_latex
from ccalc.commutators import normal_order, commutator


# ============================================================================
# RECIPE 1: Hubbard Model Hamiltonian
# ============================================================================

def hubbard_model():
    """
    Construct the Hubbard model Hamiltonian:
    H = -t ∑_{⟨i,j⟩,σ} (c†_{i,σ} c_{j,σ} + h.c.) + U ∑_i n_{i,↑} n_{i,↓}
    """
    print("\n" + "="*70)
    print("RECIPE 1: Hubbard Model")
    print("="*70)
    
    # Kinetic term
    print("\nKinetic term: -t ∑_{⟨i,j⟩,σ} (c†_{i,σ} c_{j,σ} + h.c.)")
    c_dag_i = create_operator('cdag', 'i', 'sigma')
    c_j = create_operator('c', 'j', 'sigma')
    hopping = OperatorString([c_dag_i, c_j])
    kinetic = OperatorExpression([hopping]).add_hc()
    print(f"H_kin = {kinetic}")
    
    # Interaction term
    print("\nInteraction term: U ∑_i n_{i,↑} n_{i,↓}")
    c_dag_up = create_operator('cdag', 'i', 'up')
    c_up = create_operator('c', 'i', 'up')
    c_dag_down = create_operator('cdag', 'i', 'down')
    c_down = create_operator('c', 'i', 'down')
    
    n_up = OperatorString([c_dag_up, c_up])
    n_down = OperatorString([c_dag_down, c_down])
    
    interaction = OperatorExpression([n_up]).multiply(OperatorExpression([n_down]))
    print(f"H_int = {interaction}")
    
    print("\nFull Hamiltonian: H = H_kin + H_int")


# ============================================================================
# RECIPE 2: Commutator of Fermionic Operators
# ============================================================================

def commutator_recipe():
    """
    Calculate [c†_i c_i, c†_j c_j] (commutator of number operators)
    """
    print("\n" + "="*70)
    print("RECIPE 2: Commutator of Number Operators")
    print("="*70)
    print("\nCalculate: [n_i, n_j] = [c†_i c_i, c†_j c_j]")
    
    # Build n_i
    c_dag_i = create_operator('cdag', 'i', 'sigma')
    c_i = create_operator('c', 'i', 'sigma')
    n_i = OperatorExpression([OperatorString([c_dag_i, c_i])])
    
    # Build n_j
    c_dag_j = create_operator('cdag', 'j', 'sigma')
    c_j = create_operator('c', 'j', 'sigma')
    n_j = OperatorExpression([OperatorString([c_dag_j, c_j])])
    
    # Calculate commutator
    comm = commutator(n_i, n_j)
    
    print(f"\nn_i = {n_i}")
    print(f"n_j = {n_j}")
    print(f"\n[n_i, n_j] = {comm}")
    print(f"Number of terms: {len(comm.terms)}")
    print("\nNote: Number operators on different sites commute!")


# ============================================================================
# RECIPE 3: Expectation Value Calculation
# ============================================================================

def expectation_value_recipe():
    """
    Calculate ⟨c†_i c_j⟩ with different i, j
    """
    print("\n" + "="*70)
    print("RECIPE 3: Expectation Values")
    print("="*70)
    
    # Single-particle Green's function
    print("\nSingle-particle Green's function: G_{ij} = ⟨c†_i c_j⟩")
    
    latex_in = r"\langle c^\dagger_{i,\sigma} c_{j,\sigma} \rangle"
    expr = parse_latex(latex_in)
    
    print(f"Input:  {latex_in}")
    print(f"Parsed: {expr}")
    print(f"LaTeX:  {to_latex(expr)}")
    
    # Density-density correlation
    print("\n\nDensity-density correlation: ⟨n_i n_j⟩")
    
    latex_dd = r"\langle c^\dagger_{i,\sigma} c_{i,\sigma} c^\dagger_{j,\sigma'} c_{j,\sigma'} \rangle"
    expr_dd = parse_latex(latex_dd)
    
    print(f"Input:  {latex_dd}")
    print(f"Parsed: {expr_dd}")


# ============================================================================
# RECIPE 4: Normal Ordering
# ============================================================================

def normal_ordering_recipe():
    """
    Normal order products of creation and annihilation operators.
    """
    print("\n" + "="*70)
    print("RECIPE 4: Normal Ordering")
    print("="*70)
    
    print("\nNormal order: c_i c†_j")
    c_i = create_operator('c', 'i', 'sigma')
    c_dag_j = create_operator('cdag', 'j', 'sigma')
    
    wrong_order = OperatorString([c_i, c_dag_j])
    normal = normal_order(wrong_order)
    
    print(f"Before: {wrong_order}")
    print(f"After:  {normal}")
    print("Using: c_i c†_j = δ_{ij} - c†_j c_i")
    
    print("\n\nNormal order: c_i c†_j c_k c†_l")
    c_k = create_operator('c', 'k', 'sigma')
    c_dag_l = create_operator('cdag', 'l', 'sigma')
    
    complex_product = OperatorString([c_i, c_dag_j, c_k, c_dag_l])
    normal_complex = normal_order(complex_product)
    
    print(f"Before: {complex_product}")
    print(f"After:  {normal_complex}")
    print(f"Number of terms: {len(normal_complex.terms)}")


# ============================================================================
# RECIPE 5: Spin Summation with Kronecker Delta
# ============================================================================

def spin_sum_recipe():
    """
    Demonstrate summation with Kronecker delta for spin conservation.
    """
    print("\n" + "="*70)
    print("RECIPE 5: Spin Summation")
    print("="*70)
    
    print("\nExample: ∑_σ c†_{i,σ} c_{j,σ}")
    print("This represents hopping that conserves spin")
    
    latex_in = r"\sum_{\sigma} c^\dagger_{i,\sigma} c_{j,\sigma}"
    expr = parse_latex(latex_in)
    
    print(f"\nLaTeX input:  {latex_in}")
    print(f"Parsed:       {expr}")
    print(f"LaTeX output: {to_latex(expr)}")
    
    print("\n\nWith spin indices:")
    latex_spin = r"\sum_{\sigma,\sigma'} \delta_{\sigma,\sigma'} c^\dagger_{i,\sigma} c_{j,\sigma'}"
    print(f"Before simplification: {latex_spin}")
    print(f"After ∑_{{σ'}} δ_{{σ,σ'}}:  ∑_σ c†_{{i,σ}} c_{{j,σ}}")


# ============================================================================
# RECIPE 6: Building Complex Expressions
# ============================================================================

def complex_expression_recipe():
    """
    Build complex expressions step by step.
    """
    print("\n" + "="*70)
    print("RECIPE 6: Complex Expressions")
    print("="*70)
    
    print("\nBuilding: (c†_i c_j + h.c.) × (c†_k c_l + h.c.)")
    
    # First term
    c_dag_i = create_operator('cdag', 'i', 'sigma')
    c_j = create_operator('c', 'j', 'sigma')
    term1 = OperatorExpression([OperatorString([c_dag_i, c_j])]).add_hc()
    
    # Second term
    c_dag_k = create_operator('cdag', 'k', 'sigma')
    c_l = create_operator('c', 'l', 'sigma')
    term2 = OperatorExpression([OperatorString([c_dag_k, c_l])]).add_hc()
    
    # Product
    product = term1.multiply(term2)
    
    print(f"\nFirst:  {term1}")
    print(f"Second: {term2}")
    print(f"\nProduct has {len(product.terms)} terms:")
    for i, term in enumerate(product.terms, 1):
        print(f"  {i}. {term}")


# ============================================================================
# RECIPE 7: LaTeX Workflow for Paper/Thesis
# ============================================================================

def latex_workflow_recipe():
    """
    Show complete LaTeX workflow for documentation.
    """
    print("\n" + "="*70)
    print("RECIPE 7: LaTeX Workflow for Papers")
    print("="*70)
    
    expressions = [
        (r"\sum_{i,j,\sigma} t_{ij} c^\dagger_{i,\sigma} c_{j,\sigma}", 
         "Kinetic energy"),
        (r"\sum_{i} U_i n_{i,\uparrow} n_{i,\downarrow}", 
         "On-site interaction"),
        (r"\langle c^\dagger_{i,\sigma}(\tau) c_{j,\sigma}(0) \rangle",
         "Time-dependent Green's function"),
    ]
    
    for latex, description in expressions:
        print(f"\n{description}:")
        print(f"  LaTeX: {latex}")
        try:
            expr = parse_latex(latex)
            print(f"  Parsed: {expr}")
            print(f"  Back to LaTeX: {to_latex(expr)}")
        except Exception as e:
            print(f"  (Complex expression - parse manually)")


# ============================================================================
# Main
# ============================================================================

def main():
    """Run all recipes."""
    print("\n")
    print("╔" + "="*68 + "╗")
    print("║" + " "*20 + "MANY-BODY PHYSICS COOKBOOK" + " "*22 + "║")
    print("║" + " "*17 + "Strongly Correlated Electrons" + " "*21 + "║")
    print("╚" + "="*68 + "╝")
    
    hubbard_model()
    commutator_recipe()
    expectation_value_recipe()
    normal_ordering_recipe()
    spin_sum_recipe()
    complex_expression_recipe()
    latex_workflow_recipe()
    
    print("\n" + "="*70)
    print("End of Cookbook")
    print("="*70)
    print("\nFor more details, see:")
    print("  - operators.py: Core operator classes")
    print("  - wick.py: Wick's theorem implementation")
    print("  - examples.py: More detailed examples")
    print()


if __name__ == "__main__":
    main()
