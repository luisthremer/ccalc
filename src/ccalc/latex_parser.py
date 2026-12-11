r"""
LaTeX parser for fermionic operator expressions.
Allows input and output in LaTeX format.
"""

import re
from typing import List, Tuple, Optional, Union

from .operators import (
    FermionOperator,
    OperatorString,
    OperatorExpression,
    OpType,
    Index,
    OperatorIndices,
    create_operator,
)
from .coefficients import Coefficient
from .indices import parse_index_name_from_latex
from .summation import SummedExpression, SumIndex, KroneckerDelta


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
        self.operator_pattern = re.compile(r'c(\^\{?\\dag(?:ger)?\}?)?_\{([^}]+)\}')
        self.sum_pattern = re.compile(
            r'\\sum(?:_\{([^}]+)\}|\{([^}]+)\})(?:\^\{([^}]+)\}|\^([^\\\s{}]+))?'
        )
        self.expectation_pattern = r'\\langle\s*(.*?)\s*\\rangle'
        self.delta_pattern = r'\\delta_\{([^}]+)\}'
        self.hc_pattern = r'(\\text\{h\.c\.\}|h\.c\.|\\text\{H\.c\.\})'
        self._hc_re = re.compile(self.hc_pattern)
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

        operator_expr = self._parse_expression(inner_expr)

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
                name = parse_index_name_from_latex(name_token)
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
                idx1 = Index(parse_index_name_from_latex(parts[0].strip()))
                idx2 = Index(parse_index_name_from_latex(parts[1].strip()))
                deltas.append(KroneckerDelta(idx1, idx2))

        return deltas

    # ---- expression grammar -------------------------------------------------
    #   sum     := (sign | product | 'h.c.')*          stops at ')' or end
    #   product := factor+                              stops at '+', '-', ')', 'h.c.'
    #   factor  := '(' sum ')' | operator | number | symbol | \frac{a}{b} | '*'
    # 'h.c.' conjugates everything written so far in the enclosing group, so
    # "(A - h.c.)" is A - A^dagger. Text the grammar does not know raises ValueError.

    _SKIP_RE = re.compile(r'(?:\s|\\[,;:!]|\\left|\\right|\\cdot|\*)+')
    _NUMBER_RE = re.compile(r'\d+(?:\.\d+)?')
    _SCRIPT_RE = re.compile(r'[_^](?:\{[^{}]*\}|[A-Za-z0-9])')
    _COMMAND_RE = re.compile(r'\\[A-Za-z]+')
    _FRAC_RE = re.compile(r'\\frac\s*\{([^{}]*)\}\s*\{([^{}]*)\}')

    def _parse_expression(self, text: str) -> OperatorExpression:
        expr, pos = self._parse_sum(text, 0, top_level=True)
        if pos < len(text):
            raise ValueError(f"Unbalanced ')' at position {pos} in {text!r}")
        return expr

    def _skip(self, text: str, pos: int) -> int:
        match = self._SKIP_RE.match(text, pos)
        return match.end() if match else pos

    def _parse_sum(self, text: str, pos: int, top_level: bool) -> Tuple[OperatorExpression, int]:
        terms: List[OperatorString] = []
        sign = 1
        while True:
            pos = self._skip(text, pos)
            if pos >= len(text):
                if not top_level:
                    raise ValueError(f"Missing ')' in {text!r}")
                return OperatorExpression(terms), pos
            char = text[pos]
            if char == ')':
                if top_level:
                    return OperatorExpression(terms), pos
                return OperatorExpression(terms), pos + 1
            if char in '+-':
                if char == '-':
                    sign = -sign
                pos += 1
                continue
            hc_match = self._hc_re.match(text, pos)
            if hc_match:
                conjugate = OperatorExpression(terms).dagger()
                terms.extend(t.multiply_coefficient(sign) for t in conjugate.terms)
                sign = 1
                pos = hc_match.end()
                continue
            product, pos = self._parse_product(text, pos)
            terms.extend(t.multiply_coefficient(sign) for t in product.terms)
            sign = 1

    def _parse_product(self, text: str, pos: int) -> Tuple[OperatorExpression, int]:
        result = OperatorExpression([OperatorString([])])
        while True:
            pos = self._skip(text, pos)
            if pos >= len(text) or text[pos] in '+-)' or self._hc_re.match(text, pos):
                return result, pos
            if text[pos] == '(':
                group, pos = self._parse_sum(text, pos + 1, top_level=False)
                result = result.multiply(group)
                continue
            op_match = self.operator_pattern.match(text, pos)
            if op_match:
                result = result.multiply(OperatorExpression([OperatorString([self._make_operator(op_match)])]))
                pos = op_match.end()
                continue
            coeff, pos = self._parse_coefficient_atom(text, pos)
            result = result.multiply(OperatorExpression([OperatorString([], coeff)]))

    def _make_operator(self, match: re.Match) -> FermionOperator:
        raw = [part.strip() for part in match.group(2).split(',') if part.strip()]
        if len(raw) < 2:
            raise ValueError(f"Operator needs site and spin indices: {match.group(0)!r}")
        time = Index(parse_index_name_from_latex(raw[2])) if len(raw) >= 3 else None
        indices = OperatorIndices(
            site=Index(parse_index_name_from_latex(raw[0])),
            spin=Index(parse_index_name_from_latex(raw[1])),
            time=time,
        )
        op_type = OpType.CREATION if match.group(1) is not None else OpType.ANNIHILATION
        return FermionOperator(op_type, indices)

    def _parse_coefficient_atom(self, text: str, pos: int) -> Tuple[Coefficient, int]:
        match = self._NUMBER_RE.match(text, pos)
        if match:
            return Coefficient.from_value(float(match.group(0))), match.end()

        match = self._FRAC_RE.match(text, pos)
        if match:
            num, den = match.group(1).strip(), match.group(2).strip()
            if self._NUMBER_RE.fullmatch(num) and self._NUMBER_RE.fullmatch(den) and float(den) != 0:
                return Coefficient.from_value(float(num) / float(den)), match.end()
            return Coefficient(1.0, (match.group(0),)), match.end()

        # One symbol = one letter or LaTeX command, plus optional _/^ scripts.
        # "I t" and "It" both mean I*t, as in LaTeX math mode.
        match = self._COMMAND_RE.match(text, pos) or re.compile(r'[A-Za-z]').match(text, pos)
        if not match:
            raise ValueError(f"Cannot parse {text[pos:pos + 20]!r} at position {pos} in {text!r}")
        if match.group(0) == 'c' and self._SCRIPT_RE.match(text, match.end()):
            # c with scripts is an operator; reaching here means its indices are malformed.
            raise ValueError(f"Malformed operator {text[pos:pos + 20]!r} in {text!r}")
        end = match.end()
        while True:
            script = self._SCRIPT_RE.match(text, end)
            if not script:
                break
            end = script.end()
        return Coefficient(1.0, (text[pos:end].replace(' ', ''),)), end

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
