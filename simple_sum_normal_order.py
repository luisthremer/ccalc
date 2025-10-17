from latex_parser import parse_latex
from wick import (
    apply_wick,
    inverse_normal_order_correlators,
    remove_forbidden_deltas,
)
from summation import factor_sums, format_factored_latex, translate_to_ALF

#\sum_{\sigma=0}^1 \sum_{\delta=0}^1 \sum_{\sigma^\prime=0}^1 \sum_{\delta^\prime=0}^1
CURRENT_IJ = r"(- I t (Z_{i,j} c^{\sigma\dag}_{i}(\tau) c^{\sigma}_{j}(\tau) - h.c.))"
CURRENT_LM = r"(- I t (Z_{l,m} c^{\sigma^\prime\dag}_{l}(0) c^{\sigma^\prime}_{m}(0)- h.c.))"
LATEX_INPUT = r"\sum_{i=1}^N \sum_{l=1}^N\sum_{\sigma=0}^1 \sum_{\sigma^\prime=0}^1"+rf"\braket{{{CURRENT_IJ} * {CURRENT_LM}}}"

#LATEX_INPUT= r"\sum_{i=1}^N \sum_{j=1}^N \sum_{\sigma=0}^1 \sum_{\sigma^\prime=0}^1\frac{I}{2} U  \sum_{\sigma, \sigma^\prime}\braket{\anticommutator{\sum_{\sigma^\pprime}c^{\sigma^\pprime \dag}_m(\tau)c^{\sigma^\pprime}_m(\tau)}{Z_{l,m} c_l^{\sigma, \dag}(\tau) c_m^\sigma(\tau)-h.c.}\anticommutator{\sum_{\sigma^\ppprime}c^{\sigma^\ppprime \dag}_n(\tau)c^{\sigma^\ppprime}_n(\tau)}{Z_{n,o} c_n^{\sigma^\prime \dag}(\tau) c_o^{\sigma^\prime}(\tau)-h.c.}}"


#LATEX_INPUT = r"\sum_{i=1}^N \sum_{j=1}^N \braket{ c^{\sigma\dag}_a(\tau) c^{\sigma^\prime}_b(\tau) c^{\delta\dag}_c(0) c^{\delta^\prime}_d(0) }"

FORBIDDEN_EQUALITIES = [
    ("\\tau", "0"),
    ("i", "j"),
    ("j", "l"),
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


# from latex_parser import parse_latex
# from wick import (
#     apply_wick,
#     inverse_normal_order_correlators,
#     remove_forbidden_deltas,
# )


# LATEX_INPUT = r"\sum_{i=1}^N\sum_{l=1}^N \sum_{\sigma=0}^1 \sum_{\sigma^\prime=0}^1 \braket{(- I t (Z_{i,j} c^{\sigma\dag}_{i}(\tau) c^{\sigma}_{j}(\tau) - h.c.)) * (- I t (Z_{l,m} c^{\sigma^\prime\dag}_{l}(0) c^{\sigma^\prime}_{m}(0)- h.c.))}"


# FORBIDDEN_EQUALITIES = [
#     ("\\tau", "0"),
#     ("i", "j"),
#     ("j", "l"),
# ]


# def main() -> str:
#     parsed = parse_latex(LATEX_INPUT)
#     print(parsed)
#     # wick_result = apply_wick(parsed)
#     # reordered = inverse_normal_order_correlators(wick_result)
#     # cleaned = remove_forbidden_deltas(reordered, FORBIDDEN_EQUALITIES)
#     # simplified = cleaned.simplify_deltas()
#     # result_str = simplified.to_latex()
#     # print(result_str)
#     # return result_str


# if __name__ == "__main__":
#     main()
