# Known issues

Status: open / fixed-in-branch. Found in the 2026-12 review unless noted.

| # | Issue | Status |
|---|-------|--------|
| 1 | `OperatorIndices == OperatorIndices` ignored spin/time; `Index` unhashable (subclassed non-frozen dataclass) | fixed (restructure branch, test in `tests/test_regressions.py`) |
| 2 | `dagger()` did not conjugate `I` in coefficients, so `- h.c.` current terms had the wrong sign | fixed (restructure branch, test in `tests/test_regressions.py`) |
| 3 | Parser mangled coefficients (`I t Z` merged, `\frac` broken, trailing factors dropped, `- h.c.` treated as `+ h.c.`) | fixed (restructure branch, test in `tests/test_regressions.py`) |
| 4 | `+` inside braces (`i+a_x`) split terms and produced garbage | fixed (restructure branch, test in `tests/test_regressions.py`) |
| 5 | Parser could not read its own output (`c^{\dag}`); `examples/test_basic.py` test 6 asserted a stale string | fixed (restructure branch, test in `tests/test_regressions.py`) |
| 6 | `wick.py` reaches into private helpers of `summation.py` and `commutators.py` (`_parse_delta_factor`, `_delta_symbol`) | open |
| 7 | Non-`I` symbols are assumed real when conjugating, and `Z_{i,j}` keeps its labels under h.c. (assumes $Z_{ij}=Z_{ji}$ real) | by design, documented in `CLAUDE.md` |
| 9 | One-letter symbol convention: `Uup` parses as $U\cdot u\cdot p$; a coefficient named `c` with scripts is rejected as a malformed operator | by design |
| 10 | `\delta` inside a coefficient is pulled out into `SummedExpression.deltas` before term parsing; deltas bound to one term of a sum apply to all terms | open |
| 8 | `simple_sum_normal_order.py` takes over 2 minutes for 8-operator input (Wick pairings grow as $(2n-1)!!$) | open, performance |
| 11 | `WickTheorem._pairing_sign` counts each crossing from both pairs, so crossing contractions always get sign $+$ (e.g. $\langle c^\dagger_a c_b c^\dagger_c c_d\rangle$ has the wrong sign on $\langle c^\dagger_a c_b\rangle\langle c^\dagger_c c_d\rangle$). Found by `tests/test_fock_ground_truth.py` | fixed (`fix/wick-crossing-sign`, test in `tests/test_fock_ground_truth.py`) |
