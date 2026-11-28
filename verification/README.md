# Verification archive

For the paper "Pittel's second-moment conjecture for nearly balanced stable matching markets is false, and with one
extra worker the true order is (log n)^2" (version 1, 28 November 2026).

Everything here supports a computational statement of the paper. **No proof in the paper uses any of it.**

## How to run

    python run_all.py            every check command below (39 commands), once; writes run_all_report.txt
    python run_all.py quick      the same without the commands marked SLOW

All commands are run from this folder. No absolute path, no network access, no files outside this folder.

Software used for the reported runs: Python 3.11.0 with numpy 2.4.2, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0,
numba 0.68.1 (`requirements.txt`). The exact computations use only Python integers and fractions.

## Folders

| Folder | Content | Written in |
|---|---|---|
| `order_n2/` | Sections 6, 7 and 9 of the paper (the order n^2): exact values by class, identity tests, constants of Theorem 6.3, the heuristic sums, the simulation of the classes (Table 1). `data/` holds the simulated histograms, `logs/` the original outputs. | first derivation |
| `independent_check/` | The independently written programs of the third independent reading described in Section 9 of the paper: exact values, enumeration of profiles, plain simulation with classification of all pairs (Table 2), tests of the identities. With their data files (`sim_*.npz`) and logs. | independent reading |
| `first_bounds/` | Sections 3 to 5 and Table 3 (the first lower bounds): exact checks of the pair formula, the constants of Theorem 1.2, the numerically evaluated bound of Proposition 4.1. `samples/` holds the simulated values of S behind Table 3 and behind the table of Section 10. | first derivation |
| `common/` | The simulator (`sim.py`: random market, all stable matchings by rotations) and the sampler of the market conditioned on a given matching being stable (`planted.py`), used by the two folders above; `exact.py`: an exact count for small n. | first derivation |
| `lean/` | The two Lean files and `LEAN.md` (pull requests, commit hashes, what the files prove, how to re-check). | first derivation |

Names used inside the scripts and logs, and what they are in the paper: "Proposition 1" = Proposition 6.1;
"Theorem U" or "section 7b" = Theorem 6.2; "Theorem L2" or "section 7a" = Theorem 6.3; "Theorem L3" or
"section 7c" = Theorem 6.5; "section 4" (the heuristic R(a,b)) = Section 7.2; "Lemma 2, 3, 4" = Lemmas 3.1, 3.2,
3.3; "Proposition P" = Proposition 4.1; "Theorem C" = Theorem 1.2; M0 = the fixed matching; T(a,b) = the expected
number of ordered pairs of stable matchings of class (a,b); "planted" = the market conditioned on M0 being stable.

## Check commands (all are run by `run_all.py`)

Times are those of one run on a desktop computer that was busy with other work; they are upper estimates.

### Exact values (status: certified by exact rational arithmetic)

| Id | Command | Expected output | Time |
|---|---|---|---|
| E1-E3 (E3 SLOW) | `python order_n2/exact_classes.py 2` (also `3`, `4`) | "equal: True": the sum over classes of T(a,b), with the interaction term of Proposition 6.1, equals 9/8, 40657/31104, 3652990993/2388787200 | 1 s, 1 s, 516 s |
| E4 | `python order_n2/exact_classes_fast.py 4` | the same value by a faster method; "equal True" | 1 s |
| E5 (SLOW) | `python order_n2/exact_classes_fast.py 5` | E[S^2] = 242866775489460553/136048896000000000 = 1.78514330, E[S] = 1.23780267 | 64 s |
| E6, E7 (E7 SLOW) | `python independent_check/exact_pair_sr.py 4` (also `5`) | the same fractions, from an independently written program (g coded from Lemma 3.1, not from Proposition 6.1) | 17 s, 664 s |
| E8, E9 (E9 SLOW) | `python independent_check/enum_sr.py enum 2` (also `3`) | exhaustive enumeration of all preference profiles: E[S^2] = 9/8 (288 profiles) and 40657/31104 (17,915,904 profiles) | 94 s, 82 s |
| E10, E10b (E10b SLOW) | `python first_bounds/exact_pair_fast.py 3` (also `4`) | pair formula of Lemma 3.1 against the exact value, "True" | 2 s, 518 s |
| E11 | `python first_bounds/exact_lb.py 2 3` | right side of Lemma 3.3: 233/216 = 1.0787 (n = 2) and 1.1949 (n = 3), below the exact 1.1250 and 1.3071 | 56 s |
| E12 | `python first_bounds/exact_gen_d.py 2 2 brute` | two extra workers, n = 2: E[S] = 49/48, E[S^2] = 17/16 by the formula and by enumeration | 2 s |

### Identities and constants (status: computation, floating point)

| Id | Command | Expected output | Time |
|---|---|---|---|
| I1 | `python order_n2/check_identities.py` | 13 random tests of the identities and inequalities of Section 6; last line "ALL PASS" | 108 s |
| I2 | `python independent_check/spot_sr.py` | independently written tests of the same steps, one line per check | 355 s |
| I3 | `python independent_check/classbound_small.py` | exact T(a,b) at n = 4, 5 against the class expression of Theorem 6.2 without e^21: ratios between 0.002 and 0.09 | 2 s |
| C1 | `python order_n2/l2_constant.py` | constants of Theorem 6.3: 7.210e-08 at n = 10^7 (with floors); the three inequalities of Step 3 from n = 10^4 | 9 s |
| C2 | `python first_bounds/explicit_consts.py` | the factors in the proof of Theorem 1.2 at n = 100 (0.80744, 0.92877, 0.32994, 2.45779, product 0.008696; upper constant 4.4036) | 7 s |
| C3 | `python first_bounds/chain_bound.py 1 100 200 400 800` | column 2 of Table 3: 13.6, 85.6, 405, 1706 | 18 s |

### Tables (status: computation; simulation and floating point)

| Id | Command | Expected output | Time |
|---|---|---|---|
| T1a-T1e (T1d, T1e SLOW) | `python order_n2/compare_ab.py order_n2/data/planted_ab_n50_seed11.npz` (also `n100_seed12`, `n200_seed13`, `n400_seed14`, `n800_seed15`) | Table 1: for each n the simulated mean number of stable matchings by groups of classes, next to the heuristic F and to O (the same without the same-type term). First row "all M' != M0": 8.379 / 9.039 / 6.032 at n = 50; 18.6 / 19.4 / 10.6; 43.9 / 42.2 / 19.2; 86.8 / 92.5 / 35.1; 232 / 204 / 65.7 | 16 s, 55 s, 126 s, 247 s, 530 s |
| G1-G5 (G4, G5 SLOW) | `python order_n2/pattern_sum_big.py 800` (also `3200`, `1e4`, `1e5`, `1e6`) | sum of F over all classes divided by e^-2 n: 1.89, 2.30, 2.69, 3.56, 4.50 (Section 7.4) | 66 s, 64 s, 33 s, 66 s, 58 s |
| U1, U2 (U2 SLOW) | `python order_n2/check_upper_structure.py order_n2/data/planted_ab_n100_seed12.npz 7.46` (also `n200_seed13.npz 13.07`) | "largest block ratio 0.31" (0.33 at n = 200): simulated T(a,b) against the class expression of Theorem 6.2 | 38 s, 28 s |
| T2a-T2c | `python independent_check/analyze_sr.py independent_check/sim_n50_a.npz independent_check/sim_n50_b.npz` (also `sim_n100_a.npz`, `sim_n200_a.npz`) | Table 2: E[S], E[S^2] and the shares of the classes (comparable pairs 0.725, 0.623, 0.546; a b <= n: 0.987, 0.978, 0.975) | 10 s, 13 s, 17 s |
| T2d | `python independent_check/typical_sr.py` | share of the sum of S^2 carried by the hundredth and the tenth of the markets with the most stable matchings (0.28, 0.35, 0.40 and 0.68, 0.74, 0.80), and P(S >= mean/2) | 8 s |
| T3 | `python first_bounds/summarize.py` | the simulated columns of Table 3 from `first_bounds/samples/`: E[S] = 7.458, 13.067, 22.052, 38.594 and E[S given M0 stable] = 19.33, 39.97, 86.06, 173.32 for n = 100, 200, 400, 800 | 8 s |
| T4 | `python first_bounds/typical_table.py` | the table of Section 10: Var(log S) = 0.45, 0.68, 0.90, 1.16, 1.40 for n = 25, 50, 100, 200, 400 | 5 s |

### The simulators run (small sizes)

| Id | Command | Expected output | Time |
|---|---|---|---|
| S1 | `python order_n2/planted_ab.py 30 200 3 100 1` | a short run of the sampler behind Table 1 (n = 30, 200 samples): prints E[S given M0 stable] = 5.845 (standard error 0.428) with these arguments | 10 s |
| S2 | `python independent_check/sim_sr.py 30 2000 7 run_all_tmp_sim.npz` | a short run of the independently written simulator (n = 30, 2000 markets): prints E[S] = 3.0630 and E[S^2] = 16.497 with these arguments | 187 s |

## Regenerating the saved data (long; NOT run by `run_all.py`, and not rerun for this archive)

The data files were produced by the commands below. They take from minutes to hours. The sampler and the
simulators use numpy's default generator with the seed given, so a rerun with the same library versions should
reproduce the files; this was not tested.

| Data | Command (arguments: see the script headers) |
|---|---|
| `order_n2/data/planted_ab_n<n>_seed<seed>.npz` (Table 1) | `python order_n2/planted_ab.py n samples thin burn seed` with (50, 6000, 3, 200, 11), (100, 4000, 3, 200, 12), (200, 3000, 3, 200, 13), (400, 1500, 3, 300, 14), (800, 500, 3, 300, 15). Original times 27 s, 51 s, 175 s, 431 s, 1391 s (`order_n2/logs/planted_ab.log`). |
| `independent_check/sim_n<n>_*.npz` (Table 2) | `python independent_check/sim_sr.py n N seed out.npz`; the runs and their seeds are in `independent_check/sim_big.log` (for example n = 100, N = 100000, seed 41, 257 s; n = 200, N = 40000, seed 51, 339 s). |
| `first_bounds/samples/S_n<n>_seed<seed>.npy` (plain markets) | `python common/sim.py n seed trials` (run inside `first_bounds/samples/`); one file per run, the seed is in the file name. |
| `first_bounds/samples/P_n<n>_seed<seed>.npy` (market conditioned on M0 stable) | `python common/planted.py n samples thin burn seed`; the seed is in the file name. |
| column 3 of Table 3 (right side of Lemma 3.3 by simulation) | `python first_bounds/planted_W.py n samples thin burn seed count` (general d: `planted_W_d.py`). Not rerun; the values in the paper are from the original runs, whose outputs were not kept as files. |

Not in this archive: the simulations of the balanced market from which Section 10 quotes two values of
Var(log S) (0.37 at n = 25, 0.21 at n = 400); the searches of the literature; any third-party paper, code or data.

## The Lean files

See `lean/LEAN.md`. The check of the Lean files needs the public repository and the Lean toolchain named there and
is not part of `run_all.py`.

## Result of the run made for this archive

`run_all.py` was run once from a fresh unzip of this archive, in a folder outside the project.
Result (28 November 2026, Python 3.11.0, library versions of `requirements.txt`): 39 commands, 0 failed, 4104 seconds
in total (about 68 minutes; the computer was busy with other work). The report of that run is
`run_all_report_2026-11-28.txt` in this folder (one path printed by a script was shortened in it). After the run only
this README was edited (the times above were filled in); the programs and data files are the ones that were run.
The times add up to less than the total because the table rounds and the run includes start-up.

