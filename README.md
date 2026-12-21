# Pittel's second-moment conjecture for nearly balanced stable matching markets is false

**...and with one extra worker the true order is (log n)^2**

Tohid Atashbar ([ORCID 0009-0006-9907-2777](https://orcid.org/0009-0006-9907-2777)). Version 1.3, 30 November 2026.

Archived on Zenodo: https://doi.org/10.5281/zenodo.24634627 (all versions). Version 1.3: https://doi.org/10.5281/zenodo.24671947 . Version 1.2: https://doi.org/10.5281/zenodo.24643235 . Version 1.1, with the verification
archive: https://doi.org/10.5281/zenodo.24635587 . Version 1.0, paper only: https://doi.org/10.5281/zenodo.24634628 .

Version 1.3 (30 November 2026) changes only the wording of the section "How this work was carried out": The Studio is now named in its first sentence. No statement, proof, number, certificate or program has changed.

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
| The conjecture fails for d extra workers, d/n -> 0, for every such sequence | Paper proof, checked step by step a second time with AI assistance; not formalised. Separately, the formal general statement is false already through d = 1: its negation is a theorem of the merged file of pull request 14797, and the file submitted against the general statement itself ([pull request 15561](https://github.com/lefttosolve2/open-math-agents/pull/15561)) was merged on 29 November 2026 |
| E[S_n^2] is of order n^2 with one extra worker; liminf E[S_n^2]/n^2 >= 1/(2e^3) | Paper proofs (28 November 2026), checked step by step a second time with AI assistance; not formalised |
| Exact values of E[S_n] and E[S_n^2] for n <= 5 | Computed in exact arithmetic by two independently written programs; they check the pair formula on which the proofs rest, not the order n^2 |
| The limit E[S_n^2]/n^2 -> 1/(2e^3) | Conjecture |

The results have not yet been peer reviewed, and no specialist in random matching has checked the proofs.
The second checks were carried out with the same AI system as the first derivation, so they may share
blind spots. Simulations at reachable sizes do not distinguish order n^2 from order n^2/log n; the order
rests on the proofs. Novelty: we did not find an earlier statement of these results; that does not
establish novelty.

## How this work was carried out

The work in this paper was carried out by the author with the use of the AI system Claude (Anthropic) and his own tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage,
decided which results to pursue and set the standards of verification: a claim was kept only after it had
been checked a second time and confirmed by exact computation where that was possible. Under that direction
the AI system was used to derive and check proofs, to write the formal (Lean) proofs and the programs, to
run the computations and to draft the text. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for
any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its
Executive Board, or IMF management.

## Contents

- `paper/`: the paper (PDF and LaTeX source).
- `verification/`: the verification archive: exact values of E[S_n] and E[S_n^2] for n <= 5 by two
  independently written programs, enumeration of all profiles for n = 2 and 3, tests of the identities and
  inequalities used, the constants of the theorems, the simulation tables with seeds, and the two Lean files
  with their pull-request links. `python run_all.py` runs 39 commands (about an hour on a loaded machine);
  see `verification/README.md` for what is and is not rerun.

## Licence

The paper, the text and the data are licensed under the Creative Commons Attribution 4.0 International
License (CC BY 4.0): https://creativecommons.org/licenses/by/4.0/ . The programs in `verification/` are
licensed under the MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Pittel's second-moment conjecture for nearly balanced stable matching markets is false. ...and with one extra worker the true order is (log n)^2.* Version 1.3, 30 November 2026. https://doi.org/10.5281/zenodo.24634627 (all versions); https://github.com/tatashbar/stable-matching-second-moment.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
