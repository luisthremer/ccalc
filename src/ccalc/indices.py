"""Utilities for working with operator indices and LaTeX conversions."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Union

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


def format_index_name_for_latex(name: str) -> str:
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


def _strip_braces(value: str) -> str:
    if value.startswith('{') and value.endswith('}') and len(value) > 2:
        return value[1:-1]
    return value


def parse_index_name_from_latex(token: str) -> str:
    """Convert a LaTeX index token back into its internal string name."""
    token = token.strip()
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


def base_index_name(name: str) -> str:
    """Return the undecorated base symbol for an index name."""
    if not name:
        return name

    base = name
    if '^' in base:
        base = base.split('^', 1)[0]

    while base.endswith("'"):
        base = base[:-1]

    return base


@dataclass(frozen=True)
class Index:
    """Represents a single index label (site, spin, time, etc.)."""

    name: str
    value: Optional[Union[int, str]] = None

    def __str__(self) -> str:
        if self.value is not None:
            return f"{self.name}={self.value}"
        return self.name

    def __repr__(self) -> str:
        return str(self)

    def matches(self, other: 'Index') -> bool:
        """Return whether two indices are compatible."""
        if self.name != other.name:
            return False
        if self.value is None or other.value is None:
            return True
        return self.value == other.value

    def to_latex(self) -> str:
        """Convert this index to a LaTeX-friendly token."""
        base = format_index_name_for_latex(self.name)
        if self.value is not None:
            return f"{base}={self.value}"
        return base


@dataclass(frozen=True)
class OperatorIndices:
    """Composite label (site, spin, optional time) of one operator.

    Not a subclass of ``Index``: equality and hashing must cover all three parts.
    """

    site: Index
    spin: Index
    time: Optional[Index] = None

    def __str__(self) -> str:
        parts = [str(self.site), str(self.spin)]
        if self.time:
            parts.append(str(self.time))
        return ",".join(parts)

    def matches(self, other: 'OperatorIndices') -> bool:
        if not self.site.matches(other.site):
            return False
        if not self.spin.matches(other.spin):
            return False
        if self.time and other.time and not self.time.matches(other.time):
            return False
        return True

    def to_latex(self) -> str:
        parts = [self.site.to_latex(), self.spin.to_latex()]
        if self.time:
            parts.append(self.time.to_latex())
        return ",".join(parts)
