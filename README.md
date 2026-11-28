# The second moment of the number of stable matchings in unbalanced random markets

**A conjecture of Pittel is false, and with one extra worker the true order is (log n)^2**

Tohid Atashbar. Version 1, 28 November 2026.

Paper: [`paper/second_moment_stable_matchings.pdf`](paper/second_moment_stable_matchings.pdf)
(LaTeX source in the same folder).

## What the paper says

Consider a two-sided matching market with n firms and n + 1 workers whose preference lists are independent
and uniformly random, and let S_n be the number of stable matchings. Pittel (arXiv:1701.08900) proved
E[S_n] ~ n/(e log n) and conjectured that E[S^2] = O(E[S]^2) whenever the two sides have asymptotically
equal sizes ("nearly balanced" markets).

1. With one extra worker the second moment is of order n^2: there is an absolute constant C with
   n^2/C <= E[S_n^2] <= C n^2 for all n. Hence E[S_n^2]/E[S_n]^2 is of exact order (log n)^2, and the
   conjecture fails at this precise rate.
2. liminf E[S_n^2]/n^2 >= 1/(2e^3); the paper conjectures that this is the limit.
3. For d >= 1 extra workers with d/n -> 0 the ratio E[S^2]/E[S]^2 is unbounded, so the conjecture fails for
   every sequence to which it applies.

A large second moment does not by itself say that a typical market has many stable matchings; that
question is left open.

## Status of each claim

| Claim | Status |
|---|---|
| The bounded-ratio conjecture fails with one extra worker | Machine-checked in Lean 4 and merged: [lefttosolve2/open-math-agents pull request 14797](https://github.com/lefttosolve2/open-math-agents/pull/14797) (opened 27 November 2026, merged 28 November 2026) |
| The conjecture fails for d extra workers, d/n -> 0 | Paper proof; a companion Lean file is submitted and not yet merged: [pull request 15561](https://github.com/lefttosolve2/open-math-agents/pull/15561) |
| E[S_n^2] is of order n^2 with one extra worker; the liminf bound | Paper proofs (28 November 2026), checked step by step by independent AI-assisted readings and confirmed by exact computation for n = 2, 3, 4, 5; not formalised |
| The limit E[S_n^2]/n^2 -> 1/(2e^3) | Conjecture |

The results have not yet been peer reviewed. Simulations at reachable sizes do not distinguish order n^2
from order n^2/log n; the order rests on the proofs. Novelty: the result was not found in a bounded
literature search (the paper says what was and was not searched); that does not establish novelty.

## How this work was carried out

This work was carried out by the author with extensive use of the AI system Claude (Anthropic), under the
author's direction and step-by-step guidance. The author chose the problem, set the approach at each stage,
decided which results to pursue, and required independent re-derivations, exact computations and adversarial
readings before a claim was kept. Under that direction the AI system was used to derive and check proofs, to
write the formal (Lean) proofs and the programs, to run the computations and to help draft the text. For
ideation and for checks the author uses Anthropic's Claude models and his own tool, Economic Modeling Studio
("The Studio"): https://github.com/tatashbar/Economic-Modeling-Studio. The author is responsible for the
content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its
Executive Board, or IMF management.

## Contents

- `paper/`: the paper (PDF and LaTeX source).
- Verification scripts (exact small-n values, simulations, checks of the inequalities used) will be added
  to this repository.

## Licence

No licence has been chosen yet; all rights reserved until one is added.
