from ccalc.latex_parser import parse_latex
from ccalc.wick import (
    apply_wick,
    inverse_normal_order_correlators,
    remove_forbidden_deltas,
)
from ccalc.summation import factor_sums, format_factored_latex, translate_to_ALF

# Simplified indices (removed i+a_x composite indices)
LATEX_INPUT = r"\braket{c^{s_m\dag}_{i_1}(\tau)c^{s_m}_{i_1}(\tau)c^{s_p\dag}_{i_1}(\tau)c^{s_p^\prime}_{i}(\tau)c^{s_m^\prime\dag}_{j_1}(0)c^{s_m^\prime}_{j_1}(0)c^{s_p^\prime\dag}_{j_1}(0)c^{s_p^\prime}_{j}(0)-c^{s_m\dag}_{i_1}(\tau)c^{s_m}_{i_1}(\tau)c^{s_p^\prime\dag}_{i}(\tau)c^{s_p}_{i_1}(\tau)c^{s_m^\prime\dag}_{j_1}(0)c^{s_m^\prime}_{j_1}(0)c^{s_p^\prime\dag}_{j_1}(0)c^{s_p^\prime}_{j}(0)-c^{s_m\dag}_{i_1}(\tau)c^{s_m}_{i_1}(\tau)c^{s_p\dag}_{i_1}(\tau)c^{s_p^\prime}_{i}(\tau)c^{s_m^\prime\dag}_{j_1}(0)c^{s_m^\prime}_{j_1}(0)c^{s_p^\prime\dag}_{j}(0)c^{s_p^\prime}_{j_1}(0)+c^{s_m\dag}_{i_1}(\tau)c^{s_m}_{i_1}(\tau)c^{s_p^\prime\dag}_{i}(\tau)c^{s_p}_{i_1}(\tau)c^{s_m^\prime\dag}_{j_1}(0)c^{s_m^\prime}_{j_1}(0)c^{s_p^\prime\dag}_{j}(0)c^{s_p^\prime}_{j_1}(0)}"


FORBIDDEN_EQUALITIES = [
    ("\\tau", "0"),
    ("s_m","s_p"),
    ("s_m^\\prime","s_p^\\prime")
]


def main() -> str:
    parsed = parse_latex(LATEX_INPUT)
    #print(parsed)
    wick_result = apply_wick(parsed)
    reordered = inverse_normal_order_correlators(wick_result)
    cleaned = remove_forbidden_deltas(reordered, FORBIDDEN_EQUALITIES)
    simplified = cleaned.simplify_deltas()
    factored = factor_sums(simplified)
    result_str = format_factored_latex(factored)
    result_str = translate_to_ALF(result_str)
    print(result_str)
    return result_str


if __name__ == "__main__":
    main()
