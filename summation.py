"""
Symbolic summation over lattice sites, spins, etc.
Handles implicit sums without expanding all terms.
"""

import re
from typing import List, Set, Optional, Union, Tuple, Dict
ALF_EXPECTATION_RE = re.compile(r"\\langle(?P<body>.*?)\\rangle", re.DOTALL)
ALF_ANNIHILATION_RE = re.compile(r"c_{([^}]+)}(?:\(([^)]+)\))?")
ALF_CREATION_RE = re.compile(r"c\^\{\\dag\}_{([^}]+)}(?:\(([^)]+)\))?")
from dataclasses import dataclass
from operators import (
    Index,
    OperatorExpression,
    OperatorString,
    _split_factors,
    _combine_coefficients,
    _format_index_name_for_latex,
    _parse_index_name_from_latex,
)
from simplify import simplify_expression_coefficients
@dataclass(frozen=True)


class SymbolicDelta:
    left: str
    right: str

    def contains(self, name: str) -> bool:
        return name in (self.left, self.right)

    def other(self, name: str) -> str:
        if name == self.left:
            return self.right
        if name == self.right:
            return self.left
        raise ValueError(f"Index {name} not present in delta {self}")

    def swap(self, old: str, new: str) -> 'SymbolicDelta':
        left = new if self.left == old else self.left
        right = new if self.right == old else self.right
        return SymbolicDelta(left, right)

    def is_trivial(self) -> bool:
        return self.left == self.right

    def to_factor(self) -> str:
        return _format_delta_factor(self.left, self.right)


@dataclass
class SummationResult:
    """Represents the outcome of simplifying sums with possible extractions."""
    outside: OperatorExpression
    groups: List[Tuple[List['SumIndex'], OperatorExpression]]

    def __str__(self) -> str:
        parts: List[str] = []
        if self.outside.terms:
            parts.append(str(self.outside))
        for indices, expr in self.groups:
            if not expr.terms:
                continue
            idx_str = ",".join(str(idx) for idx in indices)
            parts.append(f"∑_{{{idx_str}}} {expr}")
        if not parts:
            return "0"
        result_str = parts[0]
        for segment in parts[1:]:
            stripped = segment.lstrip()
            if stripped.startswith('-'):
                result_str += f" {segment}"
            else:
                result_str += f" + {segment}"
        return result_str

    def to_latex(self) -> str:
        parts: List[str] = []
        if self.outside.terms:
            outside_tex = self.outside.to_latex()
            if outside_tex and outside_tex != "0":
                parts.append(outside_tex)
        for indices, expr in self.groups:
            if not expr.terms:
                continue
            idx_tex = "".join(idx.to_latex() for idx in _dedupe_sum_indices(indices))
            if not idx_tex:
                parts.append(expr.to_latex())
                continue

            group_terms: List[str] = []
            for term_idx, term in enumerate(expr.terms):
                sign, body = term.to_latex_components()
                if term_idx == 0:
                    prefix = '-' if sign == '-' else ''
                else:
                    prefix = ' - ' if sign == '-' else ' + '
                group_terms.append(f"{prefix}{idx_tex}\\,{body}")

            parts.append("".join(group_terms))
        if not parts:
            return "0"
        latex_combined = parts[0]
        for segment in parts[1:]:
            stripped = segment.lstrip()
            if stripped.startswith('-'):
                latex_combined += f" {segment}"
            else:
                latex_combined += f" + {segment}"
        return latex_combined


def factor_sums(result: SummationResult) -> SummationResult:
    """Merge groups sharing the same summation indices to factor sums."""

    merged_outside = OperatorExpression([term.copy() for term in result.outside.terms]).simplify()
    if merged_outside.terms:
        merged_outside = simplify_expression_coefficients(merged_outside)

    grouped: Dict[
        Tuple[Tuple[str, Optional[Union[int, str]], Optional[Union[int, str]]], ...],
        Tuple[List[SumIndex], OperatorExpression],
    ] = {}

    order: List[Tuple[Tuple[str, Optional[Union[int, str]], Optional[Union[int, str]]], ...]] = []

    for indices, expr in result.groups:
        deduped = _dedupe_sum_indices(indices)
        key = tuple((idx.name, idx.range_start, idx.range_end) for idx in deduped)
        if key not in grouped:
            idx_copy = [SumIndex(idx.name, idx.range_start, idx.range_end) for idx in deduped]
            grouped[key] = (idx_copy, OperatorExpression())
            order.append(key)
        _, target_expr = grouped[key]
        for term in expr.terms:
            target_expr.add_term(term.copy())

    new_groups: List[Tuple[List[SumIndex], OperatorExpression]] = []
    for key in order:
        idx_copy, expr = grouped[key]
        simplified_expr = expr.simplify()
        if simplified_expr.terms:
            simplified_expr = simplify_expression_coefficients(simplified_expr)
        if simplified_expr.terms:
            new_groups.append((idx_copy, simplified_expr))

    return SummationResult(merged_outside, new_groups)


def format_factored_latex(result: SummationResult) -> str:
    """Format a ``SummationResult`` with explicit sums factored outside."""
    parts: List[str] = []
    if result.outside.terms:
        outside_tex = result.outside.to_latex()
        if outside_tex and outside_tex != "0":
            parts.append(outside_tex)

    for indices, expr in result.groups:
        if not expr.terms:
            continue
        idx_tex = "".join(idx.to_latex() for idx in _dedupe_sum_indices(indices))
        body_tex = expr.to_latex()
        if len(expr.terms) > 1:
            body_tex = f"\\left({body_tex}\\right)"
        if idx_tex:
            parts.append(f"{idx_tex}\\,{body_tex}")
        else:
            parts.append(body_tex)

    if not parts:
        return "0"

    combined = parts[0]
    for segment in parts[1:]:
        stripped = segment.lstrip()
        if stripped.startswith('-'):
            combined += f" {segment}"
        else:
            combined += f" + {segment}"
    return combined


def translate_to_ALF(latex_str: str) -> str:
    """Replace correlators with ALF-style Green's function macros."""

    def _split_indices(raw: str) -> Tuple[str, str]:
        pieces = [piece.strip() for piece in raw.split(',', 1)]
        if len(pieces) == 1:
            return pieces[0], ''
        return pieces[0], pieces[1]

    def _time_code(token: Optional[str]) -> str:
        if token is None:
            return 't'
        cleaned = token.replace('\\,', '').strip()
        if cleaned == '0':
            return '0'
        return 't'

    def _replacement(match: re.Match) -> str:
        body = match.group('body')
        cleaned = body.replace('\\,', '').strip()

        ann_match = ALF_ANNIHILATION_RE.search(cleaned)
        cre_match = ALF_CREATION_RE.search(cleaned)
        if not ann_match or not cre_match:
            return match.group(0)

        ann_raw, time1 = ann_match.group(1), ann_match.group(2)
        cre_raw, time2 = cre_match.group(1), cre_match.group(2)

        site_i, spin_i = _split_indices(ann_raw)
        site_j, spin_j = _split_indices(cre_raw)

        spin = spin_i or spin_j
        if not spin:
            return match.group(0)

        code = _time_code(time1) + _time_code(time2)
        macro = f"\\g{code}"
        return f"{macro}({site_i},{site_j},{spin})"

    return ALF_EXPECTATION_RE.sub(_replacement, latex_str)


def _parse_delta_factor(factor: str) -> Optional[SymbolicDelta]:
    """Parse a delta factor into a SymbolicDelta object."""
    factor = factor.strip()
    if not factor.startswith('\\delta_{') or not factor.endswith('}'):
        return None

    inner = factor[len('\\delta_{'):-1]
    if ',' not in inner:
        return None
    left_raw, right_raw = inner.split(',', 1)
    left = _parse_index_name_from_latex(left_raw)
    right = _parse_index_name_from_latex(right_raw)
    return SymbolicDelta(left, right)


def _format_delta_factor(left: str, right: str) -> str:
    left_str = _format_index_name_for_latex(left)
    right_str = _format_index_name_for_latex(right)
    return f"\\delta_{{{left_str},{right_str}}}"


def _term_depends_on_index(term: OperatorString, index_name: str, delta_pairs: List[SymbolicDelta]) -> bool:
    for op in term.operators:
        site = op.indices.site.name
        spin = op.indices.spin.name
        time = op.indices.time.name if op.indices.time else None
        if index_name in (site, spin, time):
            return True
    for delta in delta_pairs:
        if delta.contains(index_name):
            return True
    coeff = term.coefficient
    coeff_str = coeff if isinstance(coeff, str) else str(coeff)
    if coeff_str:
        latex_name = _format_index_name_for_latex(index_name)
        if latex_name and latex_name in coeff_str:
            return True
        if index_name in coeff_str:
            return True
    return False


def _apply_sum_index_to_term(term: OperatorString, index_name: str) -> Tuple[OperatorString, List[SymbolicDelta], bool]:
    numeric, factors = _split_factors(term.coefficient)
    delta_pairs: List[Tuple[SymbolicDelta, bool]] = []
    other_factors: List[str] = []
    for factor in factors:
        parsed = _parse_delta_factor(factor)
        if parsed:
            delta_pairs.append((parsed, parsed.contains(index_name)))
        else:
            other_factors.append(factor)

    operators = term.operators
    consumed_delta = False

    changed = True
    while changed:
        changed = False
        for idx, (delta, involved_sum_index) in enumerate(delta_pairs):
            if delta.contains(index_name):
                replacement = delta.other(index_name)
                operators = [op.substitute_index(index_name, replacement) for op in operators]
                updated: List[Tuple[SymbolicDelta, bool]] = []
                for j, (other, other_flag) in enumerate(delta_pairs):
                    if j == idx:
                        continue
                    updated_delta = other.swap(index_name, replacement)
                    updated.append((updated_delta, other_flag))
                delta_pairs = updated
                consumed_delta = True
                changed = True
                break

    # Remove trivial deltas (δ_{i,i} → 1)
    delta_pairs = [
        (delta, involved_sum_index)
        for delta, involved_sum_index in delta_pairs
        if not (delta.is_trivial() and involved_sum_index)
    ]

    # Rebuild coefficient
    coeff = numeric
    for factor in other_factors:
        coeff = _combine_coefficients(coeff, factor)
    for delta, _ in delta_pairs:
        coeff = _combine_coefficients(coeff, delta.to_factor())

    return OperatorString(operators, coeff), [delta for delta, _ in delta_pairs], consumed_delta


@dataclass
class SumIndex:
    """Represents a summation index with its range."""
    name: str
    range_start: Optional[Union[int, str]] = None
    range_end: Optional[Union[int, str]] = None
    
    def __str__(self):
        if self.range_start is not None and self.range_end is not None:
            return f"{self.name}={self.range_start}..{self.range_end}"
        return self.name
    
    def is_concrete(self) -> bool:
        """Check if this sum has concrete bounds."""
        return self.range_start is not None and self.range_end is not None

    def range_factor(self) -> Optional[Union[int, str]]:
        """Return the multiplicative factor after summing if bounds are known."""
        if self.range_start is None or self.range_end is None:
            return None

        start = self.range_start
        end = self.range_end

        # Numeric range
        if isinstance(start, int) and isinstance(end, int):
            return end - start + 1

        # Convert to strings
        start_str = str(start)
        end_str = str(end)

        if isinstance(start, int) and start == 1:
            return end_str

        if isinstance(start, int):
            adjustment = start - 1
            if adjustment == 0:
                return end_str
            return f"({end_str}-{adjustment})"

        return f"({end_str}-{start_str}+1)"

    def _format_bound_for_latex(self, value: Optional[Union[int, str]]) -> Optional[str]:
        if value is None:
            return None
        if isinstance(value, int):
            return str(value)
        return _format_index_name_for_latex(str(value))

    def to_latex(self) -> str:
        name_tex = _format_index_name_for_latex(self.name)
        if self.is_concrete():
            start_tex = self._format_bound_for_latex(self.range_start)
            end_tex = self._format_bound_for_latex(self.range_end)
            return f"\\sum_{{{name_tex}={start_tex}}}^{{{end_tex}}}"
        return f"\\sum_{{{name_tex}}}"


def _base_index_name(name: str) -> str:
    """Return the undecorated base symbol for an index name."""
    if not name:
        return name

    base = name
    if '^' in base:
        base = base.split('^', 1)[0]

    while base.endswith("'"):
        base = base[:-1]

    return base


def _dedupe_sum_indices(indices: List['SumIndex']) -> List['SumIndex']:
    result: List['SumIndex'] = []
    seen: Dict[str, Tuple[int, 'SumIndex']] = {}

    for idx in indices:
        key = idx.name
        existing = seen.get(key)

        if existing is None:
            seen[key] = (len(result), idx)
            result.append(idx)
            continue

        pos, stored = existing
        has_bounds = stored.range_start is not None or stored.range_end is not None
        new_has_bounds = idx.range_start is not None or idx.range_end is not None

        if not has_bounds and new_has_bounds:
            result[pos] = idx
            seen[key] = (pos, idx)

    return result


class KroneckerDelta:
    """
    Represents a Kronecker delta δ_{i,j}.
    Used for simplifying sums.
    """
    
    def __init__(self, index1: Index, index2: Index):
        self.index1 = index1
        self.index2 = index2
    
    def __str__(self):
        return f"δ_{{{self.index1.name},{self.index2.name}}}"
    
    def __repr__(self):
        return str(self)
    
    def to_latex(self) -> str:
        return f"\\delta_{{{self.index1.name},{self.index2.name}}}"
    
    def can_simplify_sum(self, sum_index: SumIndex) -> bool:
        """Check if this delta can eliminate a sum."""
        return (self.index1.name == sum_index.name or 
                self.index2.name == sum_index.name)
    
    def substitute_index(self, sum_index_name: str) -> Index:
        """
        When summing over a delta, return the index that remains.
        E.g., ∑_i δ_{i,j} f(i) = f(j)
        """
        if self.index1.name == sum_index_name:
            return self.index2
        elif self.index2.name == sum_index_name:
            return self.index1
        else:
            raise ValueError(f"Delta does not contain index {sum_index_name}")


class SummedExpression:
    """
    Represents a sum over operator expressions.
    E.g., ∑_{i,j} ∑_{σ,σ'} ⟨c†_{i,σ} c_{i,σ'} c†_{j,σ} c_{j,σ'}⟩
    """
    
    def __init__(self, 
                 expression: OperatorExpression,
                 sum_indices: List[SumIndex],
                 deltas: Optional[List[KroneckerDelta]] = None,
                 is_expectation: bool = False):
        self.expression = expression
        self.sum_indices = sum_indices
        self.deltas = deltas if deltas is not None else []
        self.is_expectation = is_expectation  # whether wrapped in ⟨⟩
    
    def __str__(self):
        # Build sum notation
        sum_str = ""
        if self.sum_indices:
            indices_str = ",".join(str(idx) for idx in self.sum_indices)
            sum_str = f"∑_{{{indices_str}}} "
        
        # Deltas
        delta_str = ""
        if self.deltas:
            delta_str = " ".join(str(d) for d in self.deltas) + " "
        
        # Expression
        expr_str = str(self.expression)
        if self.is_expectation:
            expr_str = f"⟨{expr_str}⟩"
        
        return sum_str + delta_str + expr_str
    
    def __repr__(self):
        return f"SummedExpression({len(self.sum_indices)} indices, {len(self.expression.terms)} terms)"
    
    def to_latex(self) -> str:
        """Convert to LaTeX notation."""
        parts = []
        
        # Sum symbols
        if self.sum_indices:
            for idx in self.sum_indices:
                parts.append(idx.to_latex())
        
        # Kronecker deltas
        for delta in self.deltas:
            parts.append(delta.to_latex())
        
        # Expression
        expr_latex = self.expression.to_latex()
        if len(self.expression.terms) > 1:
            expr_latex = f"\\left({expr_latex}\\right)"
        if self.is_expectation:
            expr_latex = f"\\langle {expr_latex} \\rangle"
        
        parts.append(expr_latex)
        
        return " ".join(parts)

    def with_expression(self, expression: OperatorExpression) -> 'SummedExpression':
        """Return a new summed expression with the same metadata but a different body."""
        indices_copy = [SumIndex(idx.name, idx.range_start, idx.range_end) for idx in self.sum_indices]
        deltas_copy = list(self.deltas)
        return SummedExpression(expression, indices_copy, deltas_copy, self.is_expectation)
    
    def simplify_deltas(self) -> SummationResult:
        """Evaluate sums term-by-term, extracting factors when deltas collapse indices."""
        by_base: Dict[str, SumIndex] = {}
        for idx in self.sum_indices:
            if idx.range_start is not None or idx.range_end is not None:
                base_name = _base_index_name(idx.name)
                stored = by_base.get(base_name)
                if stored is None or (stored.range_start is None and stored.range_end is None):
                    by_base[base_name] = idx

        for idx in self.sum_indices:
            if idx.range_start is None and idx.range_end is None:
                template = by_base.get(_base_index_name(idx.name))
                if template and (template.range_start is not None or template.range_end is not None):
                    idx.range_start = template.range_start
                    idx.range_end = template.range_end

        index_lookup: Dict[str, SumIndex] = {}
        for idx in self.sum_indices:
            existing = index_lookup.get(idx.name)
            has_bounds = idx.range_start is not None or idx.range_end is not None
            if existing is None:
                index_lookup[idx.name] = idx
            elif (existing.range_start is None and existing.range_end is None) and has_bounds:
                index_lookup[idx.name] = idx

        outside_terms: List[OperatorString] = []
        grouped_terms: Dict[Tuple[str, ...], List[OperatorString]] = {}

        for term in self.expression.terms:
            current_term = term
            remaining_names: List[str] = []

            for sum_idx in self.sum_indices:
                current_term, residual_deltas, consumed_delta = _apply_sum_index_to_term(current_term, sum_idx.name)
                depends = _term_depends_on_index(current_term, sum_idx.name, residual_deltas)
                if depends:
                    remaining_names.append(sum_idx.name)
                    continue

                if consumed_delta:
                    continue

                factor = sum_idx.range_factor()
                if factor is not None:
                    current_term = current_term.multiply_coefficient(factor)
                else:
                    remaining_names.append(sum_idx.name)

            if remaining_names:
                key = tuple(remaining_names)
                grouped_terms.setdefault(key, []).append(current_term)
            else:
                outside_terms.append(current_term)

        outside_expr = OperatorExpression(outside_terms).simplify()
        if outside_expr.terms:
            outside_expr = simplify_expression_coefficients(outside_expr)
        groups: List[Tuple[List[SumIndex], OperatorExpression]] = []

        for key, terms in grouped_terms.items():
            indices = [index_lookup[name] for name in key if name in index_lookup]
            group_expr = OperatorExpression(terms).simplify()
            if group_expr.terms:
                group_expr = simplify_expression_coefficients(group_expr)
            groups.append((indices, group_expr))

        return SummationResult(outside_expr, groups)
    
    def get_free_indices(self) -> Set[str]:
        """
        Get indices that are not summed over.
        These appear in the result.
        """
        summed = {idx.name for idx in self.sum_indices}
        
        # Extract all indices from expression
        all_indices = set()
        for term in self.expression.terms:
            for op in term.operators:
                all_indices.add(op.indices.site.name)
                all_indices.add(op.indices.spin.name)
        
        return all_indices - summed
    
    def multiply(self, other: 'SummedExpression') -> 'SummedExpression':
        """
        Multiply two summed expressions.
        Combines sum indices and multiplies expressions.
        """
        # Combine expressions
        new_expr = self.expression.multiply(other.expression)
        
        # Combine sum indices (avoiding duplicates)
        new_indices = self.sum_indices.copy()
        for idx in other.sum_indices:
            if not any(existing.name == idx.name for existing in new_indices):
                new_indices.append(idx)
        
        # Combine deltas
        new_deltas = self.deltas + other.deltas
        
        # Both should be expectations or neither
        new_is_expectation = self.is_expectation or other.is_expectation
        
        return SummedExpression(new_expr, new_indices, new_deltas, new_is_expectation)


def expectation_value(expr: OperatorExpression, 
                     sum_indices: Optional[List[SumIndex]] = None) -> SummedExpression:
    """
    Wrap an expression in expectation value brackets ⟨⟩.
    
    Args:
        expr: The operator expression
        sum_indices: Optional summation indices
    """
    if sum_indices is None:
        sum_indices = []
    
    return SummedExpression(expr, sum_indices, is_expectation=True)


def sum_over(expr: OperatorExpression, 
            indices: List[SumIndex],
            deltas: Optional[List[KroneckerDelta]] = None) -> SummedExpression:
    """
    Create a summed expression.
    
    Args:
        expr: The operator expression to sum
        indices: List of summation indices
        deltas: Optional Kronecker deltas
    """
    return SummedExpression(expr, indices, deltas)
