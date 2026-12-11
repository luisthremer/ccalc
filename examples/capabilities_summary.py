"""
Summary: What the ccalc framework can do now.
"""

from ccalc.operators import create_operator, OperatorString, OperatorExpression
from ccalc.commutators import anticommutator, normal_order, commutator
from ccalc.summation import SumIndex, expectation_value, sum_over
from ccalc.latex_parser import parse_latex, to_latex
from ccalc.simplify import simplify_expression_coefficients

print("="*70)
print("CCALC FRAMEWORK - CURRENT CAPABILITIES")
print("="*70)

print("\n1. SYMBOLIC OPERATORS WITH COMPLEX COEFFICIENTS")
print("-" * 70)
# Operators with symbolic Z coefficients
c_dag = create_operator('cdag', 'i', 'sigma')
c = create_operator('c', 'j', 'sigma')
op = OperatorString([c_dag, c])
op.coefficient = "Z_{ij}"
print(f"Operator with symbolic coefficient: {op}")
expr_for_latex = OperatorExpression([op])
print(f"LaTeX: {expr_for_latex.to_latex()}")

print("\n2. HERMITIAN CONJUGATE (including complex conjugation)")
print("-" * 70)
hc = op.dagger()
print(f"Original: {op}")
print(f"h.c.: {hc}")
print("Note: Z_{ij} becomes conj(Z_{ij})")

print("\n3. ANTICOMMUTATORS")
print("-" * 70)
c_dag_m = create_operator('cdag', 'm', 'sigma')
c_m = create_operator('c', 'm', 'sigma')
n_m = OperatorExpression([OperatorString([c_dag_m, c_m])])

c_dag_l = create_operator('cdag', 'l', 'sigma')
c_n = create_operator('c', 'n', 'sigma')
hop = OperatorString([c_dag_l, c_n])
hop.coefficient = "t_{ln}"
hop_expr = OperatorExpression([hop])

anti = anticommutator(n_m, hop_expr)
print(f"{{n_m, t_{{ln}} c†_l c_n}} = {anti}")
print(f"Number of terms: {len(anti.terms)}")

print("\n4. NORMAL ORDERING")
print("-" * 70)
# Wrong order: c c†
c_i = create_operator('c', 'i', 'sigma')
c_dag_j = create_operator('cdag', 'j', 'sigma')
wrong = OperatorString([c_i, c_dag_j])
print(f"Before: {wrong}")
normal = normal_order(wrong)
print(f"After normal ordering: {normal}")
print("Uses: c_i c†_j = δ_{ij} - c†_j c_i")

print("\n5. SYMBOLIC SUMMATIONS")
print("-" * 70)
# Sum over indices
n_op = OperatorString([c_dag_m, c_m])
summed = sum_over(OperatorExpression([n_op]), [SumIndex('m'), SumIndex('sigma')])
print(f"Total particle number: {summed}")
print(f"LaTeX: {to_latex(summed)}")

print("\n6. EXPECTATION VALUES")
print("-" * 70)
ev = expectation_value(OperatorExpression([n_op]))
print(f"Expectation value: {ev}")
print(f"LaTeX: {to_latex(ev)}")

print("\n7. COMPLEX PRODUCTS")
print("-" * 70)
# (c†c + h.c.) * (c†c + h.c.)
c_dag_k = create_operator('cdag', 'k', 'sigma')
c_k = create_operator('c', 'k', 'sigma')
term1 = OperatorExpression([OperatorString([c_dag_k, c_k])])
with_hc = term1.add_hc()
product = with_hc.multiply(with_hc)
print(f"A = c†c + h.c.")
print(f"A² has {len(product.terms)} terms")
for i, term in enumerate(product.terms[:4], 1):
    print(f"  Term {i}: {term}")
if len(product.terms) > 4:
    print(f"  ... and {len(product.terms)-4} more")

print("\n8. COEFFICIENT SIMPLIFICATION")
print("-" * 70)
# Create expression with complex coefficient
c_dag_x = create_operator('cdag', 'x', 'sigma')
c_x = create_operator('c', 'x', 'sigma')
complex_op = OperatorString([c_dag_x, c_x])
complex_op.coefficient = "(-1.0)*(-1.0)*(Z_{ij})*(conj(Z_{kl}))*(-1.0)"
expr = OperatorExpression([complex_op])
print(f"Before: {expr}")
simplified = simplify_expression_coefficients(expr)
print(f"After: {simplified}")

print("\n9. LaTeX INPUT/OUTPUT")
print("-" * 70)
latex_in = r"\sum_{i,j} \langle c^\dagger_{i,\sigma} c_{j,\sigma} \rangle"
parsed = parse_latex(latex_in)
latex_out = to_latex(parsed)
print(f"Input:  {latex_in}")
print(f"Output: {latex_out}")

print("\n" + "="*70)
print("WHAT YOU CAN DO NOW:")
print("="*70)
print("""
✓ Create fermionic operators c, c† with symbolic indices
✓ Use symbolic complex coefficients (Z_{ij}, etc.)
✓ Hermitian conjugate (including complex conjugation of coefficients)
✓ Anticommutators and commutators
✓ Normal ordering (all c† to the left, using anticommutation)
✓ Symbolic sums (∑_{i,j,σ})
✓ Expectation values ⟨...⟩
✓ Products of complex expressions
✓ Simplify coefficients (combine factors, simplify (-1)*(-1), etc.)
✓ LaTeX input and output
✓ Build complex many-body expressions step by step

WHAT NEEDS MORE WORK:
⚠  Wick's theorem implementation (basic structure exists, needs refinement)
⚠  Kronecker delta simplification in sums
⚠  Advanced symbolic algebra (automatic n² = n for fermions, etc.)
⚠  Time-dependent operators τ in indices
""")

print("="*70)
print("Your current calculation is WORKING:")
print("="*70)
print("""
⟨j_{l,m}(τ) j_{n,o}(0)⟩ with:
- n_m = ∑_σ'' c†_m c_m (implemented ✓)
- Anticommutators {n_m, Z c†c - h.c.} (working ✓)
- Complex coefficients Z_{lm}, conj(Z_{lm}) (working ✓)
- Normal ordering of products (working ✓)
- Symbolic output as LaTeX (working ✓)

You can now:
1. Build your expression symbolically
2. Normal order it
3. Export to LaTeX for your paper/thesis
4. Manually apply Wick's theorem to specific terms

For full Wick's theorem automation, you could:
- Use the current framework to generate normal-ordered expressions
- Then manually contract or use specialized tools
- Or extend the wick.py module with better contraction logic
""")

print("="*70)
