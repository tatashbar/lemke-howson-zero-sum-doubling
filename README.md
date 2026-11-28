# A doubling construction that makes the Lemke–Howson algorithm exponential from every starting label on zero-sum games

Version v1, 28 November 2026. Author: Tohid Atashbar (ORCID 0009-0006-9570-9427).

The paper is `paper/paper.pdf`.

## What the paper says

A two-player zero-sum game can be solved in polynomial time by linear programming. The Lemke–Howson
algorithm is the classical pivoting method for finding one Nash equilibrium of a two-player game; it starts
by choosing one pure strategy (a "missing label") out of all the strategies of both players.

1. **A tool (Theorem 2).** On a zero-sum game, the Lemke–Howson path with a given missing label follows the
   solutions of a linear program with a parametric objective, in which the chosen strategy receives a bonus
   that shrinks to zero. The path has at least as many pivots as the parametric value function has linear
   pieces, minus two. This may be known to specialists; it was not found stated.
2. **The doubling (Theorem 1).** Take any matrix G and vector b, and let ℓ be the number of linear pieces of
   the value of the parametrised zero-sum game G − t·1bᵀ for t ≥ 2 (a normalisation: rescaling b rescales t).
   The paper builds a zero-sum game of twice
   the size on which the Lemke–Howson algorithm needs at least ℓ − 2 pivots from every starting label of
   either player, whatever rule is used to break ties. So no choice of the starting label helps.
3. **An explicit family (Corollary 1).** Applied to the rank-1 games of Adsul, Garg, Mehta, Sohoni and von
   Stengel this gives, for every n, a zero-sum game with 2n pure strategies per player and integer payoffs of
   O(n) bits on which the algorithm needs at least 2^n − 3 pivots from each of the 4n labels. The payoffs are
   exponentially large numbers; only their bit length is linear.
4. **Computations.** For n = 1, ..., 9 the exact numbers of pivots on these games lie between 2^(n+1) and
   3·2^n − 1.

**Not new, and not claimed:** one exponentially long label (it follows from the classical examples of
parametric linear programming together with item 1; the paper checks this by exact computation on Murty's
own example); the matrix of the explicit family, which is Murty's triangular matrix rescaled (used for
rank-1 games by Adsul et al.); the fact that the parametrised game of that matrix has 2^n − 1 pieces, which
is Murty's 1980 theorem in game form; the existence of exponentially long parametric linear programs
(Murty, Goldfarb, Black). The bound 2^n − 3 is the doubling applied to Murty's phenomenon.

## Status of each claim

| Claim | Status |
|---|---|
| Theorem 2 (the tool) | proved in the paper; checked step by step by three independent AI-assisted readings (a second derivation, an adversarial reading, a reading of the whole manuscript in the manner of a referee); tested by exact computation on 800 random small games |
| Theorem 1 (the doubling) | proved in the paper; found in one AI-assisted reading and checked line by line in a further independent one; tested by exact computation on 438 instances from four other families, no counterexample |
| Corollary 1 with the bound 2^n − 3 | proved in the paper; the piece count it uses is Murty's theorem in game form (not new), with a proof included that has had two independent AI-assisted readings |
| Murty's own 1980 example in game form: one label with 12, 22, 40, 74 pivots and, after doubling, at least 18, 31, 51, 87 pivots from every label (n = 2 to 5) | exact arithmetic, one program |
| Goldfarb's deformed cube (as described by Amenta and Ziegler) in game form: after doubling, at least 14, 23, 39, 64 pivots from every label (d = 2 to 5) | exact arithmetic, one program |
| Table of path lengths, n ≤ 6 | certified by exact rational arithmetic; three independently written programs agree entry by entry |
| Table of path lengths, n = 7, 8, 9 | certified by exact arithmetic and re-verified by a second independently written program |
| Path lengths for n ≤ 4 without pivoting | exact arithmetic, one program (vertex enumeration) |
| The explicit games are nondegenerate for n ≤ 5 | exact arithmetic, one program (n ≤ 4 by a second one) |
| Exact formulas for the path lengths | observation on n ≤ 9; conjecture |

Nothing is machine-checked in a proof assistant. **The results have not yet been peer reviewed.**

## What is NOT established

- **Novelty.** The statements were not found in a bounded literature search. Searched: the papers and reports
  of Savani and von Stengel on long Lemke–Howson paths, Savani's thesis, the rank-1 paper of Adsul et al.,
  three survey chapters by von Stengel, Theobald's rank-1 paper, the homotopy paper of Goldberg, Papadimitriou
  and Savani, Sections 1 to 3 of Black (2024) on shadow paths (compared in Section 8 of the paper: neither
  result contains the other), Murty (1980) and Chapter 6 of Murty's book on linear complementarity (one line,
  one covering vector, no games), and several public repositories. **Not read at the source:** Murty's
  1978 paper itself (its results are reproduced in the chapter), Goldfarb (1983, 1994; known through the
  preprint of Amenta and Ziegler, which was read in full in one reading), the journal version
  of Adsul et al. and any list of citing papers. The claim of novelty for the doubling therefore rests on
  Murty's texts as read, on the remark of Savani and von Stengel that the classical examples do not give
  long paths from every label, and on this bounded search. The statements
  may be known to specialists.
- Whether zero-sum games with polynomially bounded payoffs can have the same property.
- Nondegeneracy of the explicit games for all n; exact path lengths for all n.
- Anything about average-case or smoothed behaviour.

## How this work was carried out

This work was carried out by the author with extensive use of the AI system Claude (Anthropic), under the
author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage,
decided which results to pursue, set the standards of verification, and required independent
re-derivations, exact computations and adversarial readings before a claim was kept. Under that direction
the AI system was used to derive and check proofs, to write the programs, to run the computations and to
draft the text. For ideation and for checks the author uses Anthropic's Claude models and his own tool,
Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio. The author is
responsible for the content and for any errors. The results have not yet been peer reviewed.

## Contents

| Path | What it is |
|---|---|
| `paper/paper.pdf` | the paper (13 pages) |
| `paper/paper.tex` | its LaTeX source; `pdflatex paper.tex`, twice, rebuilds the PDF |
| `verification/` | the programs and their outputs behind the table and the finite checks; `verification/README.md` gives one command per claim. Python 3, standard library only |
| `LICENSE` | licences |
| `.zenodo.json` | metadata for the Zenodo record |

## Licence

Paper, text and data (the output files): Creative Commons Attribution 4.0 International (CC BY 4.0).
Programs (`verification/**/*.py`): MIT License. See `LICENSE`.

## How to cite

Tohid Atashbar, "A doubling construction that makes the Lemke–Howson algorithm exponential from every
starting label on zero-sum games", version v1, 28 November 2026, Zenodo. DOI: https://doi.org/10.5281/zenodo.24636374 (version 1.0; all versions: https://doi.org/10.5281/zenodo.24636373).

The views expressed are those of the author and do not necessarily represent the views of the IMF, its
Executive Board, or IMF management.
