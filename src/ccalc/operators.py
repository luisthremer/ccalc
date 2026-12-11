"""
Fermionic operator framework for many-body physics calculations.
Preserves operator ordering and implements anticommutation relations.
"""

from typing import List, Tuple, Optional, Union, Dict
from enum import Enum

from .coefficients import (
    Coefficient,
    combine_coefficients,
    coefficient_sign_and_factors,
)
from .indices import Index, OperatorIndices


class OpType(Enum):
    """Type of fermionic operator."""
    CREATION = "creation"
    ANNIHILATION = "annihilation"

class FermionOperator:
    """
    Represents a single fermionic creation or annihilation operator.
    Maintains strict ordering - does NOT automatically commute!
    """
    
    def __init__(self, op_type: OpType, indices: OperatorIndices, coefficient: Union[Coefficient, int, float, str] = 1.0):
        self.op_type = op_type
        self.indices = indices
        self.coefficient = Coefficient.from_value(coefficient)
    
    def __str__(self):
        return self.to_latex()
    
    def __repr__(self):
        return str(self)
    
    def is_creation(self) -> bool:
        return self.op_type == OpType.CREATION
    
    def is_annihilation(self) -> bool:
        return self.op_type == OpType.ANNIHILATION
    
    def dagger(self) -> 'FermionOperator':
        """Return hermitian conjugate."""
        new_type = OpType.ANNIHILATION if self.is_creation() else OpType.CREATION
        return FermionOperator(new_type, self.indices, self.coefficient.conjugate())

    def substitute_index(self, old: str, new: str) -> 'FermionOperator':
        """Return a new operator with index `old` replaced by `new`."""
        if old == new:
            return self

        site = self.indices.site
        spin = self.indices.spin
        time = self.indices.time

        if site.name == old:
            site = Index(new, site.value)
        if spin.name == old:
            spin = Index(new, spin.value)
        if time and time.name == old:
            time = Index(new, time.value)

        if site is self.indices.site and spin is self.indices.spin and time is self.indices.time:
            return self

        new_indices = OperatorIndices(site, spin, time)
        return FermionOperator(self.op_type, new_indices, self.coefficient)

    def to_latex(self) -> str:
        """Return a LaTeX-formatted representation of the operator."""
        op_symbol = "c^{\\dag}" if self.is_creation() else "c"
        base_indices = [self.indices.site.to_latex(), self.indices.spin.to_latex()]
        formatted = f"{op_symbol}_{{{','.join(base_indices)}}}"
        if self.indices.time:
            formatted += f"({self.indices.time.to_latex()})"
        if self.coefficient == 1.0:
            return formatted
        coeff_str = str(self.coefficient).replace('*', '\\,')
        return f"{coeff_str}\\,{formatted}"
    
    def matches(self, other: 'FermionOperator') -> bool:
        """Check if two operators act on the same state (same indices)."""
        return (self.op_type == other.op_type and 
                self.indices.matches(other.indices))

class OperatorString:
    """
    Represents a product of fermionic operators in a specific order.
    Order is PRESERVED - this is crucial for fermions!
    """
    
    def __init__(self, operators: List[FermionOperator], coefficient: Union[Coefficient, int, float, str] = 1.0):
        self.operators = operators.copy()  # preserve order!
        self.coefficient = coefficient

    @property
    def coefficient(self) -> Coefficient:
        return self._coefficient

    @coefficient.setter
    def coefficient(self, value) -> None:
        self._coefficient = Coefficient.from_value(value)
    
    def __str__(self):
        return self.to_latex()
    
    def __repr__(self):
        return f"OperatorString({str(self)})"
    
    def __len__(self):
        return len(self.operators)
    
    def dagger(self) -> 'OperatorString':
        """
        Hermitian conjugate: reverse order and conjugate each operator.
        (AB)† = B†A†
        Also conjugates symbolic coefficients.
        """
        new_ops = [op.dagger() for op in reversed(self.operators)]
        new_coeff = self.coefficient.conjugate()
        return OperatorString(new_ops, new_coeff)
    
    def copy(self) -> 'OperatorString':
        """Create a copy of this operator string."""
        return OperatorString(self.operators.copy(), self.coefficient)
    
    def multiply_coefficient(self, coeff) -> 'OperatorString':
        """Multiply the coefficient (supports symbolic strings)."""
        new_coeff = combine_coefficients(self.coefficient, coeff)
        return OperatorString(self.operators, new_coeff)

    def swap_adjacent(self, index: int) -> Tuple['OperatorString', int]:
        """
        Swap operators at position index and index+1.
        Returns: (new_operator_string, sign)
        sign = -1 due to fermionic anticommutation
        """
        if index < 0 or index >= len(self.operators) - 1:
            raise ValueError(f"Cannot swap at index {index}")
        
        new_ops = self.operators.copy()
        new_ops[index], new_ops[index + 1] = new_ops[index + 1], new_ops[index]
        
        return OperatorString(new_ops, self.coefficient), -1

    def _coefficient_display_parts(self) -> Tuple[str, List[str]]:
        """Internal helper returning sign and factors for display/LaTeX."""
        return coefficient_sign_and_factors(self.coefficient)

    def to_latex_components(self) -> Tuple[str, str]:
        """Return (sign, body) for LaTeX formatting of the term."""
        sign, factors = self._coefficient_display_parts()
        if factors == ['1'] and self.operators:
            factors = []
        factor_block = ''
        if factors:
            factor_block = '\\,'.join(factors)
        operator_parts = [op.to_latex() for op in self.operators]
        parts = [block for block in [factor_block] if block]
        parts.extend(operator_parts)
        if not parts:
            body = '1'
        else:
            body = '\\,'.join(parts)
        return sign, body

    def to_latex(self) -> str:
        """Return the full LaTeX string for this operator string."""
        sign, body = self.to_latex_components()
        if sign == '-':
            return f"-{body}"
        return body

    def substitute_index(self, old: str, new: str) -> 'OperatorString':
        """Return a new operator string with the given index substitution."""
        if old == new:
            return self
        new_ops = [op.substitute_index(old, new) for op in self.operators]
        return OperatorString(new_ops, self.coefficient)

class OperatorExpression:
    """
    Represents a sum of operator strings.
    This is the main class for building complex expressions.
    """
    
    def __init__(self, terms: Optional[List[OperatorString]] = None):
        self.terms = terms if terms is not None else []
    
    def __str__(self):
        if not self.terms:
            return "0"
        return " + ".join(f"({term})" for term in self.terms)
    
    def __repr__(self):
        return f"OperatorExpression({len(self.terms)} terms)"
    
    def add_term(self, term: OperatorString):
        """Add a term to the expression."""
        self.terms.append(term)
    
    def dagger(self) -> 'OperatorExpression':
        """Hermitian conjugate of the entire expression."""
        return OperatorExpression([term.dagger() for term in self.terms])
    
    def add_hc(self) -> 'OperatorExpression':
        """Add hermitian conjugate: returns self + self†"""
        result = OperatorExpression(self.terms.copy())
        hc = self.dagger()
        result.terms.extend(hc.terms)
        return result
    
    def multiply(self, other: 'OperatorExpression') -> 'OperatorExpression':
        """
        Multiply two operator expressions.
        Distributes: (A + B)(C + D) = AC + AD + BC + BD
        Preserves order!
        Handles symbolic (string) coefficients.
        """
        result = OperatorExpression()
        for term1 in self.terms:
            for term2 in other.terms:
                new_ops = term1.operators + term2.operators
                # Symbolic coefficient handling
                c1, c2 = term1.coefficient, term2.coefficient
                new_coeff = combine_coefficients(c1, c2)
                result.add_term(OperatorString(new_ops, new_coeff))
        return result
    
    def simplify(self) -> 'OperatorExpression':
        """
        Combine terms with identical operator sequences (order and type),
        add coefficients (symbolically if needed), and remove zero terms.
        """
        from collections import defaultdict

        def ops_key(term):
            # Key captures operator type and full index data (site, spin, optional time)
            return tuple(
                (
                    op.op_type,
                    op.indices.site.name,
                    op.indices.site.value,
                    op.indices.spin.name,
                    op.indices.spin.value,
                    op.indices.time.name if op.indices.time else None,
                    op.indices.time.value if op.indices.time else None,
                )
                for op in term.operators
            )

        term_dict = defaultdict(list)
        for term in self.terms:
            key = ops_key(term)
            term_dict[key].append(term.coefficient)

        new_terms = []
        for key, coeffs in term_dict.items():
            ops = []
            for op_type, site_name, site_val, spin_name, spin_val, time_name, time_val in key:
                site_index = Index(site_name, site_val)
                spin_index = Index(spin_name, spin_val)
                time_index = Index(time_name, time_val) if time_name is not None else None
                indices = OperatorIndices(site_index, spin_index, time_index)
                op = FermionOperator(op_type, indices)
                ops.append(op)

            grouped: Dict[Tuple[str, ...], float] = {}
            for coeff in coeffs:
                coeff_obj = Coefficient.from_value(coeff)
                if coeff_obj.is_zero():
                    continue
                numeric, symbols = coeff_obj.split()
                symbol_key = tuple(sorted(symbols))
                grouped[symbol_key] = grouped.get(symbol_key, 0.0) + numeric

            for symbol_key, total in grouped.items():
                combined = Coefficient(total, list(symbol_key))
                if combined.is_zero():
                    continue
                new_terms.append(OperatorString(ops.copy(), combined))
        return OperatorExpression(new_terms)
    
    def to_latex(self) -> str:
        """Convert to LaTeX string."""
        if not self.terms:
            return "0"

        pieces: List[str] = []
        for term in self.terms:
            sign, body = term.to_latex_components()
            if not pieces:
                prefix = '-' if sign == '-' else ''
                pieces.append(f"{prefix}{body}")
            else:
                connector = " - " if sign == '-' else " + "
                pieces.append(f"{connector}{body}")

        return "".join(pieces)

def create_operator(op_type_str: str, site: str, spin: str, 
                    site_val=None, spin_val=None) -> FermionOperator:
    """
    Convenience function to create an operator.
    
    Args:
        op_type_str: 'c' for annihilation, 'cdag' or 'c†' for creation
        site: site index name (e.g., 'i', 'j')
        spin: spin index name (e.g., 'sigma', 'up', 'down')
        site_val: optional concrete value for site
        spin_val: optional concrete value for spin
    """
    op_type = OpType.CREATION if op_type_str in ['cdag', 'c†', 'c^dag'] else OpType.ANNIHILATION
    
    indices = OperatorIndices(
        site=Index(site, site_val),
        spin=Index(spin, spin_val)
    )
    
    return FermionOperator(op_type, indices)
