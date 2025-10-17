r"""
LaTeX parser for fermionic operator expressions.
Allows input and output in LaTeX format.
"""

import re
from typing import List, Tuple, Optional, Union

from operators import (
    FermionOperator,
    OperatorString,
    OperatorExpression,
    OpType,
    Index,
    OperatorIndices,
    create_operator,
    _parse_index_name_from_latex,
)
from summation import SummedExpression, SumIndex, KroneckerDelta


class LaTeXParser:
    r"""
    Parses LaTeX strings into operator expressions.

    Supported syntax:
    - c_{i,\sigma} : annihilation operator
    - c^\dagger_{i,\sigma} or c^{\dagger}_{i,\sigma} : creation operator
    - \sum_{i,j} : summation
    - \langle ... \rangle or \braket{...} : expectation value
    - \delta_{i,j} : Kronecker delta
    - + : addition
    - \text{h.c.} or h.c. : hermitian conjugate
    """

    def __init__(self):
        # Regex patterns
        self.operator_pattern = re.compile(r'c(\^\{?\\dagger\}?)?_\{([^}]+)\}')
        self.sum_pattern = re.compile(
            r'\\sum(?:_\{([^}]+)\}|\{([^}]+)\})(?:\^\{([^}]+)\}|\^([^\\\s{}]+))?'
        )
        self.expectation_pattern = r'\\langle\s*(.*?)\s*\\rangle'
        self.delta_pattern = r'\\delta_\{([^}]+)\}'
        self.hc_pattern = r'(\\text\{h\.c\.\}|h\.c\.|\\text\{H\.c\.\})'
        self.simple_operator_pattern = re.compile(
            r'c\^\{([^}]*)\}_(?:\{([^}]+)\}|([^\\\s{}(]+))(?:\(([^\)]+)\))?'
        )

    def parse(self, latex_str: str) -> SummedExpression:
        """
        Parse a complete LaTeX expression.

        Example input:
        '\\sum_{i,j}\\sum_{\\sigma,\\sigma\'} \\langle c^\\dagger_{i,\\sigma} c_{i,\\sigma\'} c^\\dagger_{j,\\sigma} c_{j,\\sigma\'} \\rangle'
        """
        latex_str = latex_str.strip()
        latex_str = self._normalize_brakets(latex_str)
        latex_str = latex_str.replace(r'\\sum{', r'\\sum_{')
        latex_str = self._normalize_simple_operators(latex_str)

        # Extract summation indices and remove the sum tokens
        sum_indices, latex_str = self._parse_summations(latex_str)

        # Check for expectation value
        is_expectation = False
        expectation_match = re.search(self.expectation_pattern, latex_str)
        if expectation_match:
            is_expectation = True
            inner_expr = expectation_match.group(1)
        else:
            inner_expr = latex_str

        # Parse Kronecker deltas
        deltas = self._parse_deltas(inner_expr)

        # Remove deltas from string
        for match in re.finditer(self.delta_pattern, inner_expr):
            inner_expr = inner_expr.replace(match.group(0), '', 1)

        # Check for hermitian conjugate
        has_hc = bool(re.search(self.hc_pattern, inner_expr))
        if has_hc:
            inner_expr = re.sub(self.hc_pattern, '', inner_expr)

        # Split by + to get terms
        terms = self._split_terms(inner_expr)

        # Parse each term
        operator_expr = OperatorExpression()
        for term in terms:
            op_string = self._parse_term(term.strip())
            if op_string:
                operator_expr.add_term(op_string)

        # Add hermitian conjugate if needed
        if has_hc:
            operator_expr = operator_expr.add_hc()

        return SummedExpression(operator_expr, sum_indices, deltas, is_expectation)

    def _normalize_brakets(self, latex_str: str) -> str:
        """Convert ``\\braket{...}`` into ``\\langle ... \\rangle``."""
        pattern = re.compile(r'\\braket\s*\{')
        result_parts: List[str] = []
        idx = 0

        while True:
            match = pattern.search(latex_str, idx)
            if not match:
                result_parts.append(latex_str[idx:])
                break

            result_parts.append(latex_str[idx:match.start()])
            cursor = match.end()
            brace_depth = 1
            inner_start = cursor

            while cursor < len(latex_str) and brace_depth > 0:
                char = latex_str[cursor]
                if char == '{':
                    brace_depth += 1
                elif char == '}':
                    brace_depth -= 1
                cursor += 1

            inner = latex_str[inner_start:cursor - 1] if cursor > inner_start else ''
            result_parts.append(f"\\langle {inner} \\rangle")
            idx = cursor

        return ''.join(result_parts)

    def _parse_summations(self, latex_str: str) -> Tuple[List[SumIndex], str]:
        """Extract summation indices and return the expression without sum tokens."""

        sum_indices: List[SumIndex] = []

        def convert_bound(token: Optional[str]) -> Optional[Union[int, str]]:
            if token is None:
                return None
            value = token.strip()
            if not value:
                return None
            if value.startswith('{') and value.endswith('}') and len(value) > 2:
                value = value[1:-1].strip()
            try:
                return int(value)
            except ValueError:
                return value

        def repl(match: re.Match) -> str:
            body = match.group(1) if match.group(1) is not None else match.group(2)
            upper = match.group(3) if match.group(3) is not None else match.group(4)

            if not body:
                return ''

            for part in body.split(','):
                token = part.strip()
                if not token:
                    continue
                range_start: Optional[Union[int, str]] = None
                name_token = token
                if '=' in token:
                    name_piece, start_piece = token.split('=', 1)
                    name_token = name_piece.strip()
                    range_start = convert_bound(start_piece)
                name = _parse_index_name_from_latex(name_token)
                range_end = convert_bound(upper)
                sum_indices.append(SumIndex(name, range_start, range_end))

            return ''

        cleaned = self.sum_pattern.sub(repl, latex_str)
        return sum_indices, cleaned

    def _parse_deltas(self, latex_str: str) -> List[KroneckerDelta]:
        """Parse Kronecker delta functions."""
        deltas = []

        for match in re.finditer(self.delta_pattern, latex_str):
            indices_str = match.group(1)
            parts = indices_str.split(',')
            if len(parts) == 2:
                idx1 = Index(_parse_index_name_from_latex(parts[0].strip()))
                idx2 = Index(_parse_index_name_from_latex(parts[1].strip()))
                deltas.append(KroneckerDelta(idx1, idx2))

        return deltas

    def _split_terms(self, expr: str) -> List[str]:
        """
        Split expression by + sign, being careful about signs.
        """
        terms = []
        current_term = ""

        for char in expr:
            if char == '+':
                if current_term.strip():
                    terms.append(current_term.strip())
                current_term = ""
            else:
                current_term += char

        if current_term.strip():
            terms.append(current_term.strip())

        return terms

    def _parse_term(self, term_str: str) -> Optional[OperatorString]:
        """
        Parse a single term (product of operators).
        """
        operators = []

        for match in self.operator_pattern.finditer(term_str):
            is_dagger = match.group(1) is not None
            indices_str = match.group(2)

            raw_indices = [idx.strip() for idx in indices_str.split(',') if idx.strip()]

            if len(raw_indices) >= 2:
                site_name = _parse_index_name_from_latex(raw_indices[0])
                spin_name = _parse_index_name_from_latex(raw_indices[1])
                time_index = None
                if len(raw_indices) >= 3:
                    time_name = _parse_index_name_from_latex(raw_indices[2])
                    time_index = Index(time_name)

                op_type = OpType.CREATION if is_dagger else OpType.ANNIHILATION
                op_indices = OperatorIndices(
                    site=Index(site_name),
                    spin=Index(spin_name),
                    time=time_index
                )

                operators.append(FermionOperator(op_type, op_indices))

        if operators:
            return OperatorString(operators)
        return None

    def _normalize_simple_operators(self, latex_str: str) -> str:
        r"""Convert shorthand like c^{\sigma}_a into c_{a,\sigma} or c^{\dagger}_{a,\sigma}."""

        def repl(match: re.Match) -> str:
            superscript = (match.group(1) or '').strip()
            subscript = match.group(2) if match.group(2) is not None else match.group(3)
            time_token = match.group(4)

            if not subscript:
                return match.group(0)

            if ',' in subscript:
                return match.group(0)

            cleaned_sup = superscript.replace(' ', '')
            dagger = False
            for marker in ('\\dagger', '\\dag'):
                if marker in cleaned_sup:
                    dagger = True
                    cleaned_sup = cleaned_sup.replace(marker, '')

            cleaned_sup = cleaned_sup.strip()
            if not cleaned_sup:
                return match.group(0)

            cleaned_sub = subscript.strip()
            if time_token:
                time_token = time_token.strip()
            elif cleaned_sub.endswith(')') and '(' in cleaned_sub:
                base, maybe_time = cleaned_sub.split('(', 1)
                maybe_time = maybe_time.rstrip(')')
                if maybe_time:
                    time_token = maybe_time.strip()
                    cleaned_sub = base.strip()
            indices_parts = [cleaned_sub, cleaned_sup]
            if time_token:
                indices_parts.append(time_token)
            indices = ",".join(indices_parts)
            if dagger:
                return f"c^{{\\dagger}}_{{{indices}}}"
            return f"c_{{{indices}}}"

        return self.simple_operator_pattern.sub(repl, latex_str)


class LaTeXFormatter:
    """
    Format operator expressions as LaTeX.
    """

    @staticmethod
    def format_operator(op: FermionOperator) -> str:
        """Format a single operator."""
        if op.is_creation():
            op_symbol = "c^\\dagger"
        else:
            op_symbol = "c"

        indices = f"{op.indices.site.name},{op.indices.spin.name}"
        return f"{op_symbol}_{{{indices}}}"

    @staticmethod
    def format_operator_string(op_string: OperatorString) -> str:
        """Format a product of operators."""
        parts = []

        if op_string.coefficient != 1.0:
            if op_string.coefficient == -1.0:
                parts.append("-")
            else:
                parts.append(str(op_string.coefficient))

        for op in op_string.operators:
            parts.append(LaTeXFormatter.format_operator(op))

        return " ".join(parts)

    @staticmethod
    def format_expression(expr: OperatorExpression) -> str:
        """Format an operator expression."""
        if not expr.terms:
            return "0"

        return " + ".join(LaTeXFormatter.format_operator_string(term) for term in expr.terms)

    @staticmethod
    def format_summed_expression(summed_expr: SummedExpression) -> str:
        """Format a complete summed expression."""
        parts = []

        if summed_expr.sum_indices:
            for idx in summed_expr.sum_indices:
                parts.append(f"\\sum_{{{idx.name}}}")

        for delta in summed_expr.deltas:
            parts.append(delta.to_latex())

        expr_str = LaTeXFormatter.format_expression(summed_expr.expression)

        if summed_expr.is_expectation:
            expr_str = f"\\langle {expr_str} \\rangle"

        parts.append(expr_str)

        return " ".join(parts)


def parse_latex(latex_str: str) -> SummedExpression:
    """Convenience function to parse LaTeX."""
    parser = LaTeXParser()
    return parser.parse(latex_str)


def to_latex(expr: SummedExpression) -> str:
    """Convenience function to format as LaTeX."""
    return LaTeXFormatter.format_summed_expression(expr)
