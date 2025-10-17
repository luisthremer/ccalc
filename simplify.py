"""
Symbolic coefficient simplification utilities.
"""

from operators import OperatorExpression, _split_factors, _format_coefficient


def simplify_expression_coefficients(expr: OperatorExpression) -> OperatorExpression:
    """Simplify coefficients by collecting numeric factors and symbolic parts."""
    for term in expr.terms:
        numeric, symbols = _split_factors(term.coefficient)
        cleaned_symbols = []
        for symbol in symbols:
            if not symbol:
                continue
            local_symbol = symbol
            while local_symbol.startswith('-'):
                numeric *= -1.0
                local_symbol = local_symbol[1:]
            stripped = local_symbol.strip()
            if stripped and stripped not in ('1', '1.0'):
                cleaned_symbols.append(stripped)

        term.coefficient = _format_coefficient(numeric, cleaned_symbols)
    return expr
