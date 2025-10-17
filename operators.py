"""
Fermionic operator framework for many-body physics calculations.
Preserves operator ordering and implements anticommutation relations.
"""

from typing import List, Tuple, Optional, Union, Dict
from dataclasses import dataclass
from enum import Enum


GREEK_LATEX = {
    "alpha": "\\alpha",
    "beta": "\\beta",
    "gamma": "\\gamma",
    "delta": "\\delta",
    "epsilon": "\\epsilon",
    "zeta": "\\zeta",
    "eta": "\\eta",
    "theta": "\\theta",
    "iota": "\\iota",
    "kappa": "\\kappa",
    "lambda": "\\lambda",
    "mu": "\\mu",
    "nu": "\\nu",
    "xi": "\\xi",
    "omicron": "\\omicron",
    "pi": "\\pi",
    "rho": "\\rho",
    "sigma": "\\sigma",
    "tau": "\\tau",
    "upsilon": "\\upsilon",
    "phi": "\\phi",
    "chi": "\\chi",
    "psi": "\\psi",
    "omega": "\\omega",
}


def _format_index_name_for_latex(name: str) -> str:
    """Return a LaTeX-friendly version of an index name."""
    if not name:
        return ""

    if name.startswith('\\'):
        return name

    prime_count = 0
    base = name
    while base.endswith("'"):
        prime_count += 1
        base = base[:-1]

    latex_name = GREEK_LATEX.get(base, base)

    if prime_count > 0:
        primes = "\\prime" * prime_count
        latex_name = f"{latex_name}^{{{primes}}}"

    return latex_name


def _parse_index_name_from_latex(token: str) -> str:
    """Convert a LaTeX index token back into its internal string name."""
    token = token.strip()

    def _strip_braces(value: str) -> str:
        if value.startswith('{') and value.endswith('}') and len(value) > 2:
            return value[1:-1]
        return value

    token = _strip_braces(token)

    if not token:
        return token

    if token.startswith('\\'):
        return token

    if '\\prime' in token:
        return token

    if '^' in token:
        base, prime_part = token.split('^', 1)
        prime_part = _strip_braces(prime_part)
        prime_count = prime_part.count('\\prime') if prime_part else 0
        return base + ("'" * prime_count)

    return token


class OpType(Enum):
    """Type of fermionic operator."""
    CREATION = "creation"
    ANNIHILATION = "annihilation"


@dataclass(frozen=True)
class Index:
    """Represents an index for an operator (site, spin, etc.)."""
    name: str  # e.g., 'i', 'j', 'sigma'
    value: Optional[Union[int, str]] = None  # concrete value or symbolic
    
    def __str__(self):
        if self.value is not None:
            return f"{self.name}={self.value}"
        return self.name
    
    def __repr__(self):
        return str(self)
    
    def matches(self, other: 'Index') -> bool:
        """Check if two indices can be considered equal."""
        if self.name != other.name:
            return False
        if self.value is None or other.value is None:
            return True  # symbolic indices can match
        return self.value == other.value

    def to_latex(self) -> str:
        """Render this index using LaTeX-friendly symbols."""
        base = _format_index_name_for_latex(self.name)
        if self.value is not None:
            return f"{base}={self.value}"
        return base


@dataclass(frozen=True)
class OperatorIndices:
    """Container for operator indices (site, spin, time, etc.)."""
    site: Index
    spin: Index
    time: Optional[Index] = None
    
    def __str__(self):
        parts = [str(self.site), str(self.spin)]
        if self.time:
            parts.append(str(self.time))
        return ",".join(parts)
    
    def matches(self, other: 'OperatorIndices') -> bool:
        """Check if indices match."""
        if not self.site.matches(other.site):
            return False
        if not self.spin.matches(other.spin):
            return False
        if self.time and other.time and not self.time.matches(other.time):
            return False
        return True

    def to_latex(self) -> str:
        """Return a LaTeX string for the full index tuple."""
        parts = [self.site.to_latex(), self.spin.to_latex()]
        if self.time:
            parts.append(self.time.to_latex())
        return ",".join(parts)


class FermionOperator:
    """
    Represents a single fermionic creation or annihilation operator.
    Maintains strict ordering - does NOT automatically commute!
    """
    
    def __init__(self, op_type: OpType, indices: OperatorIndices, coefficient: complex = 1.0):
        self.op_type = op_type
        self.indices = indices
        self.coefficient = coefficient
    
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


def _split_factors(value) -> Tuple[float, List[str]]:
    """Split a coefficient into numeric and symbolic factors."""
    numeric = 1.0
    symbols: List[str] = []
    if value in (None, 1, 1.0):
        return numeric, symbols
    if isinstance(value, (int, float)):
        numeric *= float(value)
        return numeric, symbols
    text = str(value).replace(' ', '')
    text = text.replace(')(', ')*(')
    parts = []
    depth = 0
    current = []
    for ch in text:
        if ch == '*' and depth == 0:
            part = ''.join(current)
            if part:
                parts.append(part)
            current = []
        else:
            if ch == '(':
                depth += 1
            elif ch == ')':
                depth = max(depth - 1, 0)
            current.append(ch)
    if current:
        parts.append(''.join(current))
    for part in parts:
        stripped = part
        if stripped.startswith('(') and stripped.endswith(')') and len(stripped) > 2:
            stripped = stripped[1:-1]
        sign = 1
        while stripped.startswith('-'):
            sign *= -1
            stripped = stripped[1:]
        stripped = stripped.strip()
        if not stripped:
            numeric *= sign
            continue
        if stripped in ('1', '1.0'):
            numeric *= sign
            continue
        if stripped in ('-1', '-1.0'):
            numeric *= -1.0 * sign
            continue
        try:
            numeric_value = float(stripped)
        except ValueError:
            numeric *= sign
            symbols.append(stripped)
        else:
            numeric *= sign * numeric_value
    return numeric, symbols


def _format_power(symbol: str, exponent: int) -> str:
    """Format repeated symbols as powers for LaTeX-friendly coefficients."""
    if exponent <= 1:
        return symbol
    exp_text = str(exponent)
    if len(symbol) == 1 and symbol.isalpha():
        return f"{symbol}^{exp_text}"
    return f"{symbol}^{{{exp_text}}}"


def _parse_symbol_with_power(symbol: str) -> Tuple[str, int]:
    """Split a symbol that may carry an inline power (e.g., N^2)."""
    base = symbol.strip()
    exponent = 1
    if '^' in base:
        base_part, exp_part = base.split('^', 1)
        base = base_part.strip()
        exp_candidate = exp_part.strip()
        if exp_candidate.startswith('{') and exp_candidate.endswith('}') and len(exp_candidate) > 2:
            exp_candidate = exp_candidate[1:-1].strip()
        if exp_candidate.isdigit():
            exponent = int(exp_candidate)
        else:
            base = symbol.strip()
            exponent = 1
    return base, exponent


def _format_coefficient(numeric: float, symbols: List[str]):
    """Return a canonical representation for a coefficient."""
    tol = 1e-12
    if not symbols:
        if abs(numeric) < tol:
            return 0
        if abs(numeric - round(numeric)) < tol:
            return int(round(numeric))
        return numeric

    if abs(numeric) < tol:
        return 0

    counts: Dict[str, int] = {}
    for symbol in symbols:
        if not symbol:
            continue
        base, exponent = _parse_symbol_with_power(symbol)
        if base.startswith('\\delta_{') and base.endswith('}'):
            inner = base[len('\\delta_{'):-1]
            if ',' in inner:
                left, right = inner.split(',', 1)
                if left.strip() == right.strip():
                    continue
        counts[base] = counts.get(base, 0) + exponent

    parts = [_format_power(symbol, count) for symbol, count in sorted(counts.items(), key=lambda item: item[0])]

    magnitude = abs(numeric)
    components: List[str] = []
    if abs(magnitude - 1.0) > tol:
        if abs(magnitude - round(magnitude)) < tol:
            components.append(str(int(round(magnitude))))
        else:
            components.append(f"{magnitude}")
    components.extend(parts)
    coeff_str = '*'.join(components) if components else '1'

    if numeric < 0:
        if coeff_str == '1':
            coeff_str = '-1'
        else:
            coeff_str = f"-{coeff_str}"
    return coeff_str


def _combine_coefficients(val1, val2):
    """Combine two coefficients (numeric or symbolic)."""
    num1, sym1 = _split_factors(val1)
    num2, sym2 = _split_factors(val2)
    numeric = num1 * num2
    symbols = sym1 + sym2
    if not symbols:
        return numeric
    symbol_str = '*'.join(symbols)
    if abs(numeric - 1.0) < 1e-12:
        return symbol_str
    if abs(numeric + 1.0) < 1e-12:
        return f"-{symbol_str}"
    return f"{numeric}*{symbol_str}"


def _coefficient_sign_and_factors(value) -> Tuple[str, List[str]]:
    """Return the sign and symbolic factors (sans numeric sign) for display."""
    if value in (None, 1, 1.0):
        return '', []

    numeric, symbols = _split_factors(value)
    sign_negative = numeric < 0
    numeric_abs = abs(numeric)

    cleaned_symbols: List[str] = []
    for symbol in symbols:
        if not symbol:
            continue
        local_negative = False
        while symbol.startswith('-'):
            local_negative = not local_negative
            symbol = symbol[1:]
        if local_negative:
            sign_negative = not sign_negative
        stripped = symbol.strip()
        if stripped and stripped not in ('1', '1.0'):
            cleaned_symbols.append(stripped)

    factors: List[str] = []
    if abs(numeric_abs) < 1e-12:
        return '', ['0']
    if abs(numeric_abs - 1.0) > 1e-12:
        if abs(numeric_abs - round(numeric_abs)) < 1e-12:
            factors.append(str(int(round(numeric_abs))))
        else:
            factors.append(f"{numeric_abs}")

    factors.extend(cleaned_symbols)

    if not factors:
        # pure sign case (+/-1)
        factors.append('1')

    sign = '-' if sign_negative else ''
    return sign, factors


class OperatorString:
    """
    Represents a product of fermionic operators in a specific order.
    Order is PRESERVED - this is crucial for fermions!
    """
    
    def __init__(self, operators: List[FermionOperator], coefficient: complex = 1.0):
        self.operators = operators.copy()  # preserve order!
        self.coefficient = coefficient
    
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
        # Conjugate coefficient (symbolic-aware)
        if isinstance(self.coefficient, str):
            new_coeff = f"conj({self.coefficient})"
        else:
            new_coeff = self.coefficient.conjugate() if hasattr(self.coefficient, 'conjugate') else self.coefficient
        return OperatorString(new_ops, new_coeff)
    
    def copy(self) -> 'OperatorString':
        """Create a copy of this operator string."""
        return OperatorString(self.operators.copy(), self.coefficient)
    
    def multiply_coefficient(self, coeff) -> 'OperatorString':
        """Multiply the coefficient (supports symbolic strings)."""
        new_coeff = _combine_coefficients(self.coefficient, coeff)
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
        return _coefficient_sign_and_factors(self.coefficient)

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
                new_coeff = _combine_coefficients(c1, c2)
                result.add_term(OperatorString(new_ops, new_coeff))
        return result
    
    def simplify(self) -> 'OperatorExpression':
        """
        Combine terms with identical operator sequences (order and type),
        add coefficients (symbolically if needed), and remove zero terms.
        """
        from collections import defaultdict
        import numbers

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

            if any(isinstance(c, str) for c in coeffs):
                grouped: Dict[Tuple[str, ...], float] = {}
                for coeff in coeffs:
                    if coeff == 0 or coeff == 0.0:
                        continue
                    numeric, symbols = _split_factors(coeff)
                    key = tuple(sorted(symbols))
                    grouped[key] = grouped.get(key, 0.0) + numeric

                for key, total in grouped.items():
                    if abs(total) < 1e-12:
                        continue
                    formatted = _format_coefficient(total, list(key))
                    new_terms.append(OperatorString(ops.copy(), formatted))
                continue

            # Add coefficients (symbolically if needed)
            coeff_sum = None
            for c in coeffs:
                if coeff_sum is None:
                    coeff_sum = c
                elif isinstance(coeff_sum, str) or isinstance(c, str):
                    if coeff_sum == 0 or coeff_sum == 0.0:
                        coeff_sum = c
                    elif c == 0 or c == 0.0:
                        continue
                    else:
                        coeff_sum = f"({coeff_sum})+({c})"
                else:
                    coeff_sum += c
            # Remove zero terms
            if coeff_sum == 0 or coeff_sum == 0.0:
                continue
            formatted = _format_coefficient(coeff_sum, [])
            if formatted == 0:
                continue
            new_terms.append(OperatorString(ops.copy(), formatted))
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
