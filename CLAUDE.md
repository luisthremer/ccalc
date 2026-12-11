# ccalc

Symbolic second-quantization algebra for strongly correlated electrons: parse LaTeX operator expressions, apply Wick's theorem, normal-order, simplify symbolic sums/deltas, print LaTeX or ALF macros.

## Layout
- `src/ccalc/` package. Pipeline: `latex_parser` -> `wick` -> `commutators.normal_order` -> `summation.simplify_deltas` -> `to_latex` / `translate_to_ALF`.
- `coefficients.py` = `Coefficient` (numeric * symbols). `indices.py` = `Index`, `OperatorIndices`, name<->LaTeX helpers.
- `tests/` unit tests (stdlib `unittest`, no dependencies). `examples/` runnable scripts. `docs/` overview, known issues, branching.

## Commands
- Install: `python -m pip install -e .`
- Test: `python -m unittest discover -s tests -v`
- Smoke: `python examples/test_basic.py && python examples/test_wick.py`

## Rules that are easy to break
- Operator order is physics. Never sort or commute operators outside `commutators.py`/`wick.py`; swapping two fermion operators costs a sign.
- `Index` and `OperatorIndices` are frozen dataclasses on purpose (hashable, value equality over all fields). Do not subclass one from the other.
- Coefficients are `Coefficient` objects. Strings/floats are accepted only at the edge (`Coefficient.from_value`). `I` is the imaginary unit; every other symbol is assumed real, so `dagger()` flips only the sign of `I`.
- The parser must fail loudly (`ValueError`) on text it does not understand. A silently dropped factor gives a plausible but wrong formula.
- A bug fix needs a test in `tests/` that fails without it.
- Equations in docs/answers use MathJax.
- No third-party dependencies. Never sympy, especially not `sympy.physics.secondquant`: the owner finds it hard to understand. Write the small stdlib version.

## Workflow
Branching and commit rules: `docs/BRANCHING.md`. Open problems: `docs/KNOWN_ISSUES.md`. CI runs the tests on every PR; keep it green.
