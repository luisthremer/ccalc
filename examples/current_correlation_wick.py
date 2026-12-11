"""
Symbolic calculation of the current-current correlation function
with normal ordering and Wick's theorem.
"""

from ccalc.operators import create_operator, OperatorString, OperatorExpression
from ccalc.commutators import anticommutator, normal_order
from ccalc.summation import SumIndex, expectation_value, sum_over
from ccalc.latex_parser import to_latex
from ccalc.wick import apply_wick, no_spin_flip
from ccalc.simplify import simplify_expression_coefficients

# Helper: Symbolic complex number Z_{a,b}
def Z(a, b):
    return f"Z_{{{a},{b}}}"

def n_m(m, spin_index='sigma_pp'):
    """
    n_m = sum_{sigma''} c†_{m,sigma''} c_{m,sigma''}
    """
    sigma_pp = spin_index
    cdag = create_operator('cdag', m, sigma_pp)
    c = create_operator('c', m, sigma_pp)
    op = OperatorString([cdag, c])
    return sum_over(OperatorExpression([op]), [SumIndex(sigma_pp)])

def current_operator(l, m, sigma, tau, Z_lm, hc=True):
    """
    j_{l,m}(tau) = { n_m, Z_{l,m} c†_{l,sigma} c_{m,sigma} - h.c. }
    n_m is a sum over sigma''
    """
    # n_m as sum
    n_m_sum = n_m(m)
    # Hopping term: Z_{l,m} c†_{l,sigma} c_{m,sigma}
    cdag_l = create_operator('cdag', l, sigma)
    c_m = create_operator('c', m, sigma)
    hop = OperatorString([cdag_l, c_m])
    hop.coefficient = Z_lm
    # Hermitian conjugate: Z* c†_{m,sigma} c_{l,sigma}
    cdag_m = create_operator('cdag', m, sigma)
    c_l = create_operator('c', l, sigma)
    hop_hc = OperatorString([cdag_m, c_l])
    hop_hc.coefficient = f"conj({Z_lm})"
    diff = OperatorExpression([hop, hop_hc.multiply_coefficient(-1)])
    # Anticommutator {n_m, ...} (sum over sigma'')
    anti = anticommutator(n_m_sum.expression, diff)
    # Sum over sigma'' bleibt erhalten
    return sum_over(anti, n_m_sum.sum_indices)

def main():
    l, m, n, o = 'l', 'm', 'n', 'o'
    tau = 'tau'
    sigma = 'sigma'
    sigma_p = "sigma'"
    U = 'U'
    # Build j_{l,m}(tau)
    j_lm = current_operator(l, m, sigma, tau, Z(l, m))
    # Build j_{n,o}(0)
    j_no = current_operator(n, o, sigma_p, '0', Z(n, o))
    # Sum over sigma, sigma'
    sum_indices = [SumIndex(sigma), SumIndex(sigma_p)]
    # Product: anticommutator * anticommutator
    product = j_lm.expression.multiply(j_no.expression)
    # Prefactor: (i/2) U
    prefactor = f"(i/2) {U}"
    for term in product.terms:
        term.coefficient = f"{prefactor}*{term.coefficient}" if term.coefficient != 1.0 else prefactor
    # Normal ordering
    print("Applying normal ordering...")
    normal_terms = []
    for term in product.terms:
        no = normal_order(term)
        normal_terms.extend(no.terms)
    normal = OperatorExpression(normal_terms).simplify()
    
    # Simplify coefficients (combine (-1.0)*(-1.0), etc.)
    normal = simplify_expression_coefficients(normal)
    
    # Wrap in expectation value and sum
    all_sum_indices = sum_indices + j_lm.sum_indices + j_no.sum_indices
    expr = expectation_value(normal, all_sum_indices)
    
    print(f"\nNormal ordered expression has {len(normal.terms)} terms")
    print("\nLaTeX output (normal ordered, simplified):")
    print(to_latex(expr))
    
    # Wick's theorem (without constraints to see all contractions)
    print("\nApplying Wick's theorem...")
    wick_result = apply_wick(expr)
    
    print("\nLaTeX output (Wick's theorem, all contractions):")
    print(to_latex(wick_result))

if __name__ == "__main__":
    main()
