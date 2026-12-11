"""Helpers for manipulating symbolic/numeric coefficients."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import List, Sequence, Tuple, Dict, Union

TOL = 1e-12


def _split_factors_raw(value) -> Tuple[float, List[str]]:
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
    parts: List[str] = []
    depth = 0
    current: List[str] = []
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


def format_power(symbol: str, exponent: int) -> str:
    """Format repeated symbols as powers for LaTeX-friendly coefficients."""
    if exponent <= 1:
        return symbol
    exp_text = str(exponent)
    if len(symbol) == 1 and symbol.isalpha():
        return f"{symbol}^{exp_text}"
    return f"{symbol}^{{{exp_text}}}"


_POWER_RE = re.compile(r'^(.*?)\^(?:\{(\d+)\}|(\d))$')


def parse_symbol_with_power(symbol: str) -> Tuple[str, int]:
    """Split a symbol that ends in an integer power (``N^2``, ``\\delta_{a,b}^{2}``).

    Only a trailing ``^n`` counts, so a prime inside an index (``s^\\prime``) is untouched.
    """
    text = symbol.strip()
    match = _POWER_RE.match(text)
    if not match:
        return text, 1
    return match.group(1).strip(), int(match.group(2) or match.group(3))


def canonical_delta(base: str) -> str:
    """Order the two indices of ``\\delta_{a,b}`` so that delta_{a,b} == delta_{b,a}."""
    if base.startswith('\\delta_{') and base.endswith('}'):
        inner = base[len('\\delta_{'):-1]
        if ',' in inner:
            left, right = (part.strip() for part in inner.split(',', 1))
            left, right = sorted((left, right))
            return f"\\delta_{{{left},{right}}}"
    return base


def format_coefficient(numeric: float, symbols: List[str]):
    """Return a canonical representation for a coefficient."""
    if not symbols:
        if abs(numeric) < TOL:
            return 0
        if abs(numeric - round(numeric)) < TOL:
            return int(round(numeric))
        return numeric

    if abs(numeric) < TOL:
        return 0

    counts: Dict[str, int] = {}
    for symbol in symbols:
        if not symbol:
            continue
        base, exponent = parse_symbol_with_power(symbol)
        if base.startswith('\\delta_{') and base.endswith('}'):
            inner = base[len('\\delta_{'):-1]
            if ',' in inner:
                left, right = inner.split(',', 1)
                if left.strip() == right.strip():
                    continue
        if base.startswith('\\delta_{'):
            # Kronecker deltas are symmetric and idempotent: delta^2 = delta.
            counts[canonical_delta(base)] = 1
            continue
        counts[base] = counts.get(base, 0) + exponent

    # I is the imaginary unit: I^2 = -1, so only I^0 or I^1 survives.
    i_power = counts.pop('I', 0)
    if (i_power // 2) % 2:
        numeric = -numeric
    if i_power % 2:
        counts['I'] = 1

    parts = [format_power(symbol, count) for symbol, count in sorted(counts.items(), key=lambda item: item[0])]

    magnitude = abs(numeric)
    components: List[str] = []
    if abs(magnitude - 1.0) > TOL:
        if abs(magnitude - round(magnitude)) < TOL:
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


def _canonicalize_components(numeric: float, symbols: Sequence[str]) -> Tuple[float, Tuple[str, ...]]:
    """Return canonical numeric and symbol tuple."""
    formatted = format_coefficient(numeric, list(symbols))
    if formatted == 0:
        return 0.0, ()
    if isinstance(formatted, (int, float)):
        return float(formatted), ()
    canonical_numeric, canonical_symbols = _split_factors_raw(formatted)
    return canonical_numeric, tuple(canonical_symbols)


@dataclass(frozen=True)
class Coefficient:
    """Canonical representation of a symbolic/numeric coefficient."""

    numeric: float = 1.0
    symbols: Tuple[str, ...] = ()

    def __post_init__(self) -> None:
        numeric, symbols = _canonicalize_components(self.numeric, self.symbols)
        object.__setattr__(self, 'numeric', numeric)
        object.__setattr__(self, 'symbols', tuple(symbols))

    @classmethod
    def from_value(cls, value: Union['Coefficient', int, float, str]) -> 'Coefficient':
        if isinstance(value, cls):
            return value
        numeric, symbols = _split_factors_raw(value)
        return cls(numeric, tuple(symbols))

    @classmethod
    def zero(cls) -> 'Coefficient':
        return cls(0.0, ())

    @classmethod
    def one(cls) -> 'Coefficient':
        return cls(1.0, ())

    def split(self) -> Tuple[float, List[str]]:
        return self.numeric, list(self.symbols)

    def is_zero(self) -> bool:
        return abs(self.numeric) < TOL

    def is_one(self) -> bool:
        return abs(self.numeric - 1.0) < TOL and not self.symbols

    def __bool__(self) -> bool:
        return not self.is_zero()

    def __str__(self) -> str:
        formatted = format_coefficient(self.numeric, list(self.symbols))
        return str(formatted)

    def __repr__(self) -> str:
        return f"Coefficient(numeric={self.numeric}, symbols={self.symbols})"

    def __eq__(self, other) -> bool:  # type: ignore[override]
        if isinstance(other, Coefficient):
            return (
                abs(self.numeric - other.numeric) < TOL
                and tuple(self.symbols) == tuple(other.symbols)
            )
        if isinstance(other, (int, float, str)):
            return self == Coefficient.from_value(other)
        return NotImplemented

    def __hash__(self) -> int:
        rounded_numeric = round(self.numeric, 12) if not self.is_zero() else 0
        return hash((rounded_numeric, self.symbols))

    def __mul__(self, other):  # type: ignore[override]
        if isinstance(other, Coefficient):
            numeric = self.numeric * other.numeric
            symbols: Tuple[str, ...] = self.symbols + other.symbols
            return Coefficient(numeric, symbols)
        if isinstance(other, (int, float, str)):
            return self * Coefficient.from_value(other)
        if hasattr(other, '__rmul__'):
            result = other.__rmul__(self)  # type: ignore[attr-defined]
            if result is not NotImplemented:
                return result
        return NotImplemented

    def __rmul__(self, other):  # type: ignore[override]
        if isinstance(other, (int, float, str, Coefficient)):
            return Coefficient.from_value(other) * self
        return NotImplemented

    def __neg__(self) -> 'Coefficient':
        return Coefficient(-self.numeric, self.symbols)

    def conjugate(self) -> 'Coefficient':
        # Only the imaginary unit I flips; every other symbol is assumed real.
        numeric = -self.numeric if 'I' in self.symbols else self.numeric
        return Coefficient(numeric, self.symbols)

    def to_value(self):
        formatted = format_coefficient(self.numeric, list(self.symbols))
        return formatted


def split_factors(value) -> Tuple[float, List[str]]:
    """Split raw values or ``Coefficient`` instances into components."""
    if isinstance(value, Coefficient):
        return value.numeric, list(value.symbols)
    return _split_factors_raw(value)


def combine_coefficients(val1, val2) -> Coefficient:
    """Combine two coefficients (numeric or symbolic)."""
    coeff1 = Coefficient.from_value(val1)
    coeff2 = Coefficient.from_value(val2)
    return coeff1 * coeff2


def coefficient_sign_and_factors(value) -> Tuple[str, List[str]]:
    """Return the sign and symbolic factors (sans numeric sign) for display."""
    coeff = Coefficient.from_value(value)
    if coeff.is_zero():
        return '', ['0']

    sign = '-' if coeff.numeric < 0 else ''
    magnitude = abs(coeff.numeric)

    factors: List[str] = []
    if abs(magnitude - 1.0) > TOL:
        if abs(magnitude - round(magnitude)) < TOL:
            factors.append(str(int(round(magnitude))))
        else:
            factors.append(f"{magnitude}")

    factors.extend(coeff.symbols)

    if not factors:
        factors.append('1')

    return sign, factors
