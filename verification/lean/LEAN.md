# The Lean files

Two Lean 4 files, written for this project. They are copies of the files in the public repository
`lefttosolve2/open-math-agents` on GitHub (the repository behind lefttosolve.com).

| File | What it ends with | Pull request | Status on 28 November 2026 | SHA-256 of the file |
|---|---|---|---|---|
| `Arxiv.1701.08900.second_moment_one_extra_worker.lean` | `OMA.disproof`: the negation of `Arxiv.«1701.08900».second_moment_one_extra_worker` | https://github.com/lefttosolve2/open-math-agents/pull/14797 (opened 27 Nov 2026 23:51 UTC; head commit `ea775d99c20049d2e53f906b9d8b7673405046ba`) | MERGED 28 Nov 2026 16:02 UTC, merge commit `4093c8c2eb4234db381283cd2a425ab95bcf1e39` | `9d36229cfcf2d74c9cb1d32e3cef4e56afd16d582f8d2408855697428c840208` |
| `Arxiv.1701.08900.second_moment.lean` | `OMA.disproof`: the negation of `Arxiv.«1701.08900».second_moment` (the general statement), through the sequence d_n = 1 | https://github.com/lefttosolve2/open-math-agents/pull/15561 (opened 28 Nov 2026 00:16 UTC; head commit `bb86df935b07cda53b11d7d9ddd33a8612cb88d0`) | MERGED 29 Nov 2026 05:15 UTC (merge commit `ecbfda5a465ea4051c0a2a05d2378b6e336e8929`) | `89cd0e2e83d7a7fca74abb3bf97b978265b283c3cc514e4d0cc6d219c1c7f7d9` |

Both files are 4,184 lines, contain no `sorry`, no `native_decide` and no axiom declaration, and use only the
axioms `propext`, `Classical.choice`, `Quot.sound`. The two files share the same proof and differ in their
header and in the final theorem.

What the merged file proves (main statements, in namespace `OMA`):

- `expected_le`: for n >= 200000, E[S_n] <= 10 n/log n;
- `second_moment_lower`: for n = 16 P^4 with P >= 200, E[S_n^2] >= e^-75 n^2/(115200 log n);
- `not_second_moment`: there is no C > 0 with E[S_n^2] <= C E[S_n]^2 for all sufficiently large n;
- `not_second_moment_general`: the general statement fails (take d_n = 1);
- `OMA.disproof`: the negation of the formal statement.

It does NOT prove the order n^2 of the second moment (Theorem 1.1 of the paper), any upper bound for E[S_n^2],
or Proposition 6.1.

## The statement they refer to

The files import `FormalConjectures.Arxiv.«1701.08900».SecondMoment` from the library *formal-conjectures*
(Google DeepMind, Apache-2.0; not included here). The statement was contributed there by B. Cowgill
(pull request 7852 of google-deepmind/formal-conjectures, merged 9 November 2026).

## How to re-check

The files were checked by the continuous integration of the repository above, and locally with its tool
(`tools/oma.sh check <problem id>`), against formal-conjectures at commit
`9097e2f90e66d2f6244209cb1c07f7120d17ec53` with Lean `leanprover/lean4:v4.33.1` and the Mathlib revision pinned
by that commit (v4.33.1). To repeat: clone `lefttosolve2/open-math-agents`, run `tools/oma.sh setup`, then
`tools/oma.sh check Arxiv.1701.08900.second_moment_one_extra_worker`. A build takes several minutes after the
Mathlib cache is downloaded. This check is not part of `run_all.py`, because it needs that repository and the
Lean toolchain; it was not rerun for this archive.
