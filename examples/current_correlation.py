"""
Symbolic calculation of the current-current correlation function
⟨j_{l,m}(τ) j_{n,o}(0)⟩ for strongly correlated electrons.
"""

from ccalc.operators import create_operator, OperatorString, OperatorExpression
from ccalc.commutators import anticommutator
from ccalc.summation import SumIndex, expectation_value
from ccalc.latex_parser import to_latex

# Helper: Symbolic complex number Z_{a,b}
def Z(a, b):
    return f"Z_{{{a},{b}}}"  # as string for LaTeX

def current_operator(l, m, sigma, tau, Z_lm, hc=True):
    """
    Build j_{l,m}(tau) = { n_m(tau), Z_{l,m} c_l^{sigma†}(tau) c_m^sigma(tau) - h.c. }
    """
    # Number operator n_m(τ)
    cdag_m = create_operator('cdag', m, sigma, None, None)
    c_m = create_operator('c', m, sigma, None, None)
    n_m = OperatorString([cdag_m, c_m])
    
    # Hopping term: Z_{l,m} c_l† c_m
    cdag_l = create_operator('cdag', l, sigma, None, None)
    hop = OperatorString([cdag_l, c_m])
    hop.coefficient = Z_lm
    
    # Hermitian conjugate: Z* c_m† c_l
    cdag_m2 = create_operator('cdag', m, sigma, None, None)
    c_l = create_operator('c', l, sigma, None, None)
    hop_hc = OperatorString([cdag_m2, c_l])
    hop_hc.coefficient = f"conj({Z_lm})"  # symbolic complex conjugate
    
    # Difference: Z c_l† c_m - Z* c_m† c_l
    diff = OperatorExpression([hop, hop_hc.multiply_coefficient(-1)])
    
    # Anticommutator {n_m, ...}
    anti = anticommutator(OperatorExpression([n_m]), diff)
    return anti

def main():
    # Indices
    l, m, n, o = 'l', 'm', 'n', 'o'
    tau = 'tau'
    sigma = 'sigma'
    sigma_p = "sigma'"
    U = 'U'
    i = 'i'
    
    # Build j_{l,m}(tau)
    j_lm = current_operator(l, m, sigma, tau, Z(l, m))
    # Build j_{n,o}(0)
    j_no = current_operator(n, o, sigma_p, '0', Z(n, o))
    
    # Sum over sigma, sigma'
    sum_indices = [SumIndex(sigma), SumIndex(sigma_p)]
    
    # Product: anticommutator * anticommutator
    product = j_lm.multiply(j_no)
    # Prefactor: (i/2) U
    prefactor = f"(i/2) {U}"
    for term in product.terms:
        term.coefficient = f"{prefactor}*{term.coefficient}" if term.coefficient != 1.0 else prefactor

    # Simplify before expectation value
    simplified = OperatorExpression(product.terms).simplify()
    expr = expectation_value(simplified, sum_indices)

    # Output LaTeX
    print("LaTeX output (simplified):")
    print(to_latex(expr))

if __name__ == "__main__":
    main()
