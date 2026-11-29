# Verification package

For: "A doubling construction that makes the Lemke–Howson algorithm exponential from every starting label on
zero-sum games" (version v1.1, 29 November 2026).

Everything here is Python, standard library only (the module `fractions` for exact rational arithmetic).
Tested with Python 3.11.0 on Windows. No packages to install, no data files, no network access.
Run every command from inside this folder (`verification/`). All arithmetic is exact; there is no floating
point anywhere.

## The programs

The programs were written with the AI system Claude (Anthropic) under the author's direction (see the paper,
Section 9). The three path-length programs were written independently of one another, without shared code.

| Folder | What it is | Relation to the others |
|---|---|---|
| `program_A_original/` | the first program (27 November 2026) | – |
| `program_B_second_reader/` | written for the second, independent derivation of the proofs (28 November 2026) | written without reusing program A; `checks2.py cross` imports program A only to compare the two |
| `program_C_third/` | written for the adversarial reading (28 November 2026), from the textbook description of the algorithm | written without reading programs A and B |
| `referee_checks/` | written for the reading of the whole manuscript and of Murty's texts (28 November 2026): `check_lemmas.py`, `check_param.py`, `check_doubling.py`, `murty_check.py`, `goldfarb_check.py`; and, added on 29 November 2026 for version 1.1, `murty_rank1_check.py` | an independently written check of the lemmas, of Theorem 2 and of the doubling theorem; `check_param.py` and `check_doubling.py` use program C for the Lemke–Howson paths and their own code for the numbers of pieces; `murty_rank1_check.py` imports nothing from the other programs |

## One command per claim

Times: measured on 28 November 2026, each command run once from a fresh copy of this folder outside the
project, on a computer that was running other jobs (so they are upper estimates). The log is
`outputs/fresh_run_timing.txt`; the outputs of that run are the files `outputs/fresh_*.txt`.

| Claim in the paper | Command | Expected output |
|---|---|---|
| Table 1, n = 1..6 (program C) | `python program_C_third/lh_verify.py 6` | six lines; columns "min" and "max" read 4 4, 8 11, 16 23, 32 47, 64 95, 128 191; "ties" 0; "block 2 equal" True |
| Table 1, n = 1..9 (program C) | `python program_C_third/lh_verify.py 9` | as `outputs/C_table_n1_to_9.txt`; n = 9: min 1024, max 1535 (20 minutes to over an hour, depending on the load) |
| Table 1 without pivoting, n = 1..4 (program C) | `python program_C_third/lh_verify.py brute 4` | last column "agrees (both polytopes simple; ...)" on every line |
| Table 1, n = 1..6 (program A) | `python program_A_original/lh_blocks.py 6` | the same lengths |
| Table 1, n = 1..9 (program B) | `python program_B_second_reader/lh2.py 9` | as `outputs/B_out_lengths.txt` |
| Saddle points of the explicit family, all S and all labels, n ≤ 6, p = 3 and 4, two values of C | `python referee_checks/check_lemmas.py 6` | every line ends "... hold exactly; lambda_S, s_S, mu_S, w_S pairwise distinct" |
| The same ingredients, n ≤ 7 (program A) | `python program_A_original/verify_special.py 7 5` | "all bonus-equilibrium checks passed" on every line |
| The same ingredients, n ≤ 9 (program B) | `python program_B_second_reader/checks2.py special 9` | "facts (a),(b),(c) hold, both blocks, all i0 and j0" on every line |
| Theorem 2 on 800 random small games, degenerate ones included | `python referee_checks/check_param.py 800 1 -3 3` | "800 games, 4770 paths, 2376 with ties; ... no violation of Theorem 2" |
| Theorem 1 (doubling) on 438 instances from four other families | the eleven commands below | every instance line ends "OK" and every summary line says "counterexamples 0" |
| Murty's theorems on his line and his 2^n intervals (n ≤ 6); for p = 3 and n ≤ 6, the vector D·u_S of Lemma 7 is a strictly complementary solution with support S of the complementarity problem of Murty's matrix with right-hand side α_S·π − 2·t_S·e, for every nonempty S (Section 8 of the paper); Murty's 1980 example in game form, one label and the doubled game (n = 2 to 5) | `python referee_checks/murty_check.py 6 5` | lines "A, B: all 2^n complementary vectors on Murty's intervals, in his order ...", "C (p = 3): all 2^n − 1 supports strictly complementary ...", and for n = 2..5 "D1 ... LH path with that missing label 12 / 22 / 40 / 74 pivots", "D2: l = 5 / 9 / 17 / 33 ... fewest pivots over row labels 18 / 31 / 51 / 87" |
| Relation between Murty's matrix and von Stengel's rank-1 game (A, Aᵀ) (Section 8 of the paper, parts (a) and (b); Section 7, item (7)): identities; the line π − γe meets the interior of all 2^n cones; place of the rank-1 condition; symmetric equilibria (p = 2, 3, 4, n ≤ 7); all equilibria (p = 2, n ≤ 6; p = 3, n ≤ 5; p = 4, n ≤ 4) | `python referee_checks/murty_rank1_check.py 7 6` | as `outputs/murty_rank1_check_7_6.txt`: Part 1, three lines ending "True"; Part 2, for p = 2 "condition met in the interior for 1 sets, at an endpoint for 2^n − 2" and "distinct points 2^(n−1)", for p = 3 and 4 "in the interior for 2^n − 1 sets, at an endpoint for 0", on every line "outside for 0" and every comparison "True"; Part 3, for p = 2 "extreme equilibria" 1, 2, 4, 8, 16, 32, all symmetric, "largest 1", and for p = 3 and 4 "extreme equilibria" 2^n − 1 (under a minute) |
| Goldfarb's deformed cube (as described by Amenta and Ziegler) in game form and its doubled game, d = 2 to 5 | `python referee_checks/goldfarb_check.py 5` | four lines; "shadow ... 2^d vertices", "l = 4 / 6 / 12 / 22", fewest pivots over all labels 14 / 23 / 39 / 64 |
| The explicit games are nondegenerate for n ≤ 5 | `python program_B_second_reader/checks2.py nondeg 5` | as `outputs/B_out_nondeg.txt` (over an hour) |

The doubling test (`check_doubling.py FAMILY ARG TRIALS SEED`; 200 + 200 + 4 + 6 + 28 = 438 instances):

```
python referee_checks/check_doubling.py rand 9 200 1
python referee_checks/check_doubling.py rand 3 200 1
python referee_checks/check_doubling.py poly 3 1 1
python referee_checks/check_doubling.py poly 5 1 1
python referee_checks/check_doubling.py poly 8 1 1
python referee_checks/check_doubling.py poly 12 1 1
python referee_checks/check_doubling.py polyT 4 3 1
python referee_checks/check_doubling.py polyT 7 3 1
python referee_checks/check_doubling.py adsulp 3 20 1
python referee_checks/check_doubling.py adsulp 4 6 1
python referee_checks/check_doubling.py adsulp 5 2 1
```

For each instance it computes, exactly, the number ℓ of pieces of the value of G − t·1bᵀ on [2, ∞), the
Lemke–Howson path lengths from all labels of the doubled game (C = 20B there), and for the smaller instances
the numbers of pieces of all value functions, and compares them with the bounds of Theorem 1.

Notes.
- The theorems of the paper carry numbers that differ from those in the comments of some programs, which
  were written for an earlier draft: "Theorem 2" is the same theorem throughout (the tool); "Lemmas 3, 4, 5"
  in `check_lemmas.py` and "facts (a), (b), (c)" in programs A and B are the saddle points of the explicit
  family, now Lemma 7 and the pairs of Lemmas 5 and 6 at the parameters t_S; "Proposition G" in
  `check_doubling.py` is Theorem 1. The bound printed by program C in its third column, 2^(n−1) − 2, is the
  bound of the earlier draft; the paper now proves 2^n − 3.
- `check_param.py` takes TRIALS SEED LOW HIGH (entries are uniform integers between LOW and HIGH).
- Program C checks, at every pivot, that both points are feasible and that every label except the missing one
  is present, and at the end that the normalised pair is an equilibrium of the original matrix.

## What these computations do and do not establish

- Table 1: exact arithmetic. Lines n ≤ 6 rest on three independently written programs, lines n = 7, 8, 9 on
  two (B and C). For n ≤ 4 the lengths were also obtained without pivoting.
- The theorems of the paper are proved in the paper. The computations illustrate them and check their
  ingredients on finite ranges; they are not the proofs. In the random families of the doubling test ℓ is
  small (1 to 5); the instances with larger ℓ are the polygon families and perturbations of the paper's own
  matrix.
- Nondegeneracy of the explicit games is verified for n ≤ 5 only. It is not proved for all n, and the
  theorems do not need it.
- The exact formulas for the path lengths (2^(n+1), 3·2^n − 1, and the dependence on the label) are
  observations on n ≤ 9, not theorems.
- The programs have been checked against one another and by the assertions they contain; they have not been
  reviewed by a third party.
