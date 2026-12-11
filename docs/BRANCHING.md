# Branching

Small project, one maintainer: keep it simple.

- `master` is always green and releasable. CI must pass; no direct pushes except docs typos.
- `develop` is optional. Skip it unless two long-lived efforts overlap.
- Work happens on short branches off `master`, merged by pull request (squash). Delete the branch after merging.

| Prefix | Use | Example |
|--------|-----|---------|
| `fix/` | bug fix, with a regression test | `fix/hc-sign` |
| `feat/` | new capability | `feat/alf-export-v2` |
| `refactor/` | no behavior change | `refactor/package-layout` |
| `docs/` | documentation only | `docs/known-issues` |

Rules
1. One topic per branch. A refactor and a bug fix never share a PR: refactors must not change results.
2. Every bug fix adds a test that fails before the fix.
3. Physics results change only in `fix/` or `feat/` PRs, and the PR text says which formula changed and why.
4. Commit messages: imperative, one line, body explains why.
5. Tag releases `vMAJOR.MINOR.PATCH` on `master`; bump `version` in `pyproject.toml` in the same commit.
