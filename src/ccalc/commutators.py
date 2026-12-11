"""
Commutators and anticommutators for fermionic operators.
"""

from typing import List, Tuple
from .operators import FermionOperator, OperatorString, OperatorExpression
from .simplify import simplify_expression_coefficients


class Commutator:
    """
    Represents a commutator [A, B] = AB - BA
    """
    
    def __init__(self, A: OperatorExpression, B: OperatorExpression):
        self.A = A
        self.B = B
    
    def evaluate(self) -> OperatorExpression:
        """Evaluate the commutator."""
        AB = self.A.multiply(self.B)
        BA = self.B.multiply(self.A)
        
        # Subtract: AB - BA
        result = OperatorExpression(AB.terms)
        for term in BA.terms:
            # Add term with negative coefficient
            neg_term = term.multiply_coefficient(-1)
            result.add_term(neg_term)
        
        return result


class Anticommutator:
    """
    Represents an anticommutator {A, B} = AB + BA
    
    For fermions, the fundamental anticommutation relations are:
    {c_i, c_j} = 0
    {c†_i, c†_j} = 0
    {c_i, c†_j} = δ_{ij}
    """
    
    def __init__(self, A: OperatorExpression, B: OperatorExpression):
        self.A = A
        self.B = B
    
    def evaluate(self) -> OperatorExpression:
        """Evaluate the anticommutator."""
        AB = self.A.multiply(self.B)
        BA = self.B.multiply(self.A)
        
        # Add: AB + BA
        result = OperatorExpression(AB.terms + BA.terms)
        return result


def _delta_symbol(op_ann: FermionOperator, op_cre: FermionOperator) -> str:
    """Return symbolic Kronecker delta δ_{i,j} δ_{σ,σ'} ..."""
    parts = []
    # Site index
    if op_ann.indices.site and op_cre.indices.site:
        left = op_ann.indices.site.to_latex()
        right = op_cre.indices.site.to_latex()
        parts.append(f"\\delta_{{{left},{right}}}")
    # Spin index
    if op_ann.indices.spin and op_cre.indices.spin:
        left = op_ann.indices.spin.to_latex()
        right = op_cre.indices.spin.to_latex()
        parts.append(f"\\delta_{{{left},{right}}}")
    # Time index if present
    if op_ann.indices.time and op_cre.indices.time:
        left = op_ann.indices.time.to_latex()
        right = op_cre.indices.time.to_latex()
        parts.append(f"\\delta_{{{left},{right}}}")
    if not parts:
        return "1"
    return "*".join(parts)


def apply_anticommutation_relation(op1: FermionOperator, 
                                  op2: FermionOperator) -> Tuple[OperatorExpression, int]:
    """
    Apply fermionic anticommutation relations to swap two adjacent operators.
    
    Returns:
        (expression, sign): The resulting expression and the sign from swapping
    
    Anticommutation relations:
    - {c_i, c_j} = 0  →  c_i c_j = -c_j c_i
    - {c†_i, c†_j} = 0  →  c†_i c†_j = -c†_j c†_i
    - {c_i, c†_j} = δ_{ij}  →  c_i c†_j = δ_{ij} - c†_j c_i
    """
    
    # Case 1: both annihilation or both creation
    # Just swap with minus sign
    if (op1.is_annihilation() and op2.is_annihilation()) or \
       (op1.is_creation() and op2.is_creation()):
        swapped = OperatorString([op2, op1])
        return OperatorExpression([swapped.multiply_coefficient(-1)]), -1
    
    # Case 2: c_i c†_j = δ_{ij} - c†_j c_i
    if op1.is_annihilation() and op2.is_creation():
        result = OperatorExpression()
        delta_coeff = _delta_symbol(op1, op2)
        result.add_term(OperatorString([], delta_coeff))
        swapped = OperatorString([op2, op1], -1.0)
        result.add_term(swapped)
        return result, -1
    
    # Case 3: c†_i c_j = δ_{ij} - c_j c†_i
    else:  # op1.is_creation() and op2.is_annihilation()
        result = OperatorExpression()
        delta_coeff = _delta_symbol(op2, op1)
        result.add_term(OperatorString([], delta_coeff))
        swapped = OperatorString([op2, op1], -1.0)
        result.add_term(swapped)
        return result, -1


def normal_order(op_string: OperatorString) -> OperatorExpression:
    """
    Put operators in normal order: all creation operators to the left.
    
    Uses fermionic anticommutation relations.
    Returns an expression because anticommutators can produce multiple terms.
    """
    return _normal_order_term(op_string)


def normal_order_expression(expr: OperatorExpression) -> OperatorExpression:
    """Normal order every term in an operator expression and simplify coefficients."""
    ordered_terms: List[OperatorString] = []
    for term in expr.terms:
        ordered_terms.extend(normal_order(term).terms)
    combined = OperatorExpression(ordered_terms).simplify()
    return simplify_expression_coefficients(combined)


def _normal_order_term(term: OperatorString) -> OperatorExpression:
    """Recursively apply anticommutation relations until the term is normal ordered."""
    for idx in range(len(term.operators) - 1):
        left = term.operators[idx]
        right = term.operators[idx + 1]
        if left.is_annihilation() and right.is_creation():
            expr, _ = apply_anticommutation_relation(left, right)
            result = OperatorExpression()
            for new_term in expr.terms:
                combined_ops = term.operators[:idx] + new_term.operators + term.operators[idx + 2:]
                combined_coeff = term.multiply_coefficient(new_term.coefficient).coefficient
                combined = OperatorString(combined_ops, combined_coeff)
                ordered_subexpr = _normal_order_term(combined)
                for ordered_term in ordered_subexpr.terms:
                    result.add_term(ordered_term)
            return result
    return OperatorExpression([term])


def commutator(A: OperatorExpression, B: OperatorExpression) -> OperatorExpression:
    """Convenience function to compute [A, B]."""
    return Commutator(A, B).evaluate()


def anticommutator(A: OperatorExpression, B: OperatorExpression) -> OperatorExpression:
    """Convenience function to compute {A, B}."""
    return Anticommutator(A, B).evaluate()
