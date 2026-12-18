# A doubling construction that makes the Lemke–Howson algorithm exponential from every starting label on zero-sum games

Version v1.4, 14 December 2026. Author: Tohid Atashbar (ORCID 0009-0006-9907-2777).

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
3. **An explicit family (Corollary 1).** Applied to the rank-1 games with 2^n − 1 equilibria of von Stengel
   (arXiv:1211.2405, 2012; reproduced in Adsul, Garg, Mehta, Sohoni and von Stengel) this gives, for every n, a zero-sum game with 2n pure strategies per player and integer payoffs of
   O(n) bits on which the algorithm needs at least 2^n − 3 pivots from each of the 4n labels. The payoffs are
   exponentially large numbers; only their bit length is linear.
4. **Computations.** For n = 1, ..., 9 the exact numbers of pivots on these games lie between 2^(n+1) and
   3·2^n − 1.

**Not new, and not claimed:** one exponentially long label (exponential running time on some zero-sum games is
asserted, without a construction, in von Stengel's 2002 survey, and one long label follows from the classical
examples of parametric linear programming together with item 1; the paper checks this by exact computation on Murty's
own example); long paths from every row label of one player on games that are not square, which follow from a
theorem of A. E. Black and L. Xue (arXiv:2607.11628, 2026) together with item 1 (Section 8 of the paper);
the game of the explicit family and its 2^n − 1 equilibria, one for each nonempty support,
which are Theorem 1 of B. von Stengel, "Rank-1 games with exponentially many Nash equilibria",
arXiv:1211.2405 (2012), reproduced as Theorem 21 of Adsul et al.; the first statement of Lemma 7, which is
that theorem; the existence of exponentially long parametric linear programs (Murty, Goldfarb, Black). The
bound 2^n − 3 is the doubling applied to von Stengel's rank-1 games.

**Relation to Murty's example (Section 8 of the paper).** The game matrix A and Murty's triangular matrix M
(ones on the diagonal, twos below) satisfy Aᵀ = D M D with D = diag(p, ..., p^n). Best replies of one player
correspond to solutions of Murty's complementarity problem on a line, which for ratio p = 2 is Murty's line.
An equilibrium of the rank-1 game needs one more scalar condition. For p = 2 that condition is met in the
interior of a complementary cone only for the support {1}, and the game is degenerate; in exact computation it
has 2^(n−1) symmetric equilibria for n ≤ 7 and no other equilibria for n ≤ 6. For p = 3 and 4 the condition is
met in the interior of every cone (n ≤ 7). So Murty's example is the degenerate boundary case
p = 2 of von Stengel's family, and the count 2^n − 1 is von Stengel's result. The identities are proved in the
paper; the statements on cones and equilibria are computed (n ≤ 7 for p = 2, 3, 4; all equilibria of the
p = 2 game for n ≤ 6).

## Changes from version 1

Version 1.4 (14 December 2026) adds the relation to a theorem of A. E. Black and L. Xue (arXiv:2607.11628, 2026) on shadow paths: together with the tool of this paper (Theorem 2) it gives long Lemke–Howson paths from all labels of one player, on games that are not square and whose entries are not controlled; it does not give the doubling theorem, the explicit square games with payoffs of O(n) bits, or long paths from the labels of both players. The abstract, the Introduction and the section on earlier work now say this. The same section also reports an example of A. E. Black (personal communication) on how polynomial bit size can be reached in a statement of the type of his earlier theorem on shadow paths. No theorem, proof, bound, table, certificate or program has changed.

Version 1.3 (5 December 2026) adds the reference to one sentence of von Stengel's survey in the Handbook of Game Theory (2002, Section 5), which says that the Lemke–Howson algorithm has exponential running time for some specifically constructed, even zero-sum, games; the survey gives no construction or reference for it and does not say for which starting labels it holds. Earlier versions did not mention this sentence. It is now quoted in the Introduction and cited in the section on earlier work. No statement, proof, number, certificate or program has changed.

Version 1.2 (30 November 2026) changes only the wording of the section "How this work was carried out": The Studio is now named in its first sentence. No statement, proof, number, certificate or program has changed.

Version 1.1 (29 November 2026) corrects an attribution: version 1 credited the game of the explicit family
and the count 2^n − 1 to Murty and to Adsul et al.; they are due to von Stengel (arXiv:1211.2405, 2012). The
relation to Murty's example is now stated exactly, and so is the link between Theorem 2 and homotopy methods
(only one direction is proved and used, for zero-sum games; reference to Balthasar, Econ. Theory 42 (2010),
and to Govindan and Wilson). Three references, an acknowledgement and one program with its output
(`verification/referee_checks/murty_rank1_check.py`) are added. No theorem, proof, bound or table has
changed.

## Status of each claim

| Claim | Status |
|---|---|
| Theorem 2 (the tool) | proved in the paper; checked step by step three times with AI assistance (a second derivation, a check of the four points of Section 6, a check of the whole manuscript); tested by exact computation on 800 random small games |
| Theorem 1 (the doubling) | proved in the paper; checked line by line a second time with AI assistance; tested by exact computation on 438 instances from four other families, no counterexample |
| Corollary 1 with the bound 2^n − 3 | proved in the paper; the equilibria it uses are von Stengel's theorem (2012; not new), with a proof included that was written out and then checked line by line once more, with AI assistance |
| Relation between Murty's matrix and von Stengel's games (Section 8) | identities proved in the paper; cones, scalar condition and symmetric equilibria computed in exact arithmetic for n ≤ 7 and p = 2, 3, 4 by two separately written programs; all equilibria of the p = 2 game for n ≤ 6 by one program |
| Murty's own 1980 example in game form: one label with 12, 22, 40, 74 pivots and, after doubling, at least 18, 31, 51, 87 pivots from every label (n = 2 to 5) | exact arithmetic, one program |
| Goldfarb's deformed cube (as described by Amenta and Ziegler) in game form: after doubling, at least 14, 23, 39, 64 pivots from every label (d = 2 to 5) | exact arithmetic, one program |
| Table of path lengths, n ≤ 6 | certified by exact rational arithmetic; three independently written programs agree entry by entry |
| Table of path lengths, n = 7, 8, 9 | certified by exact arithmetic and re-verified by a second independently written program |
| Path lengths for n ≤ 4 without pivoting | exact arithmetic, one program (vertex enumeration) |
| The explicit games are nondegenerate for n ≤ 5 | exact arithmetic, one program (n ≤ 4 by a second one) |
| Exact formulas for the path lengths | observation on n ≤ 9; conjecture |

Nothing is machine-checked in a proof assistant. **The results have not yet been peer reviewed.**

## What is NOT established

- **Novelty.** We did not find the statements in the literature: not in the papers and reports
  of Savani and von Stengel on long Lemke–Howson paths, in Savani's thesis, in three survey chapters by von
  Stengel, or in the papers on rank-1 games of von Stengel (2012), Adsul et al. and Theobald. The closest
  earlier work is compared in Section 8 of the paper: Black (2024) on shadow paths (neither
  result contains the other), and Murty (1980) and Chapter 6 of Murty's book on linear complementarity (one line,
  one covering vector, no games). Murty's 1978 paper is quoted as reproduced in that chapter, and the statement
  of Govindan and Wilson (2003) as given by Balthasar (2010). Goldfarb's papers (1983, 1994) are known to us
  only through the descriptions of Amenta and Ziegler, of Savani and von Stengel and of Black. The claim of
  novelty for the doubling therefore rests on the content of
  Murty's texts, on the remark of Savani and von Stengel that the classical examples do not give
  long paths from every label, and on our not having found an earlier statement. The statements
  may be known to specialists.
- Whether zero-sum games with polynomially bounded payoffs can have the same property.
- Nondegeneracy of the explicit games for all n; exact path lengths for all n.
- Anything about average-case or smoothed behaviour.

## How this work was carried out

The work in this paper was carried out by the author with the use of the AI system Claude (Anthropic) and his own tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage,
decided which results to pursue and set the standards of verification: a claim was kept only after it had
been checked a second time and confirmed by exact computation. Under that direction
the AI system was used to derive and check proofs, to write the programs, to run the computations and to
draft the text. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is
responsible for the content and for any errors. The results have not yet been peer reviewed.

## Contents

| Path | What it is |
|---|---|
| `paper/paper.pdf` | the paper (15 pages) |
| `paper/paper.tex` | its LaTeX source; `pdflatex paper.tex`, twice, rebuilds the PDF |
| `verification/` | the programs and their outputs behind the table and the finite checks; `verification/README.md` gives one command per claim. Python 3, standard library only |
| `LICENSE` | licences |
| `.zenodo.json` | metadata for the Zenodo record |

## Licence

Paper, text and data (the output files): Creative Commons Attribution 4.0 International (CC BY 4.0).
Programs (`verification/**/*.py`): MIT License. See `LICENSE`.

## How to cite

Tohid Atashbar, "A doubling construction that makes the Lemke–Howson algorithm exponential from every
starting label on zero-sum games", version v1.4, 14 December 2026, Zenodo. DOI of version 1.4: https://doi.org/10.5281/zenodo.25212806 (all versions: https://doi.org/10.5281/zenodo.24636373 ; version 1.3: https://doi.org/10.5281/zenodo.24850963 ; version 1.2: https://doi.org/10.5281/zenodo.24671952 ; version 1.1: https://doi.org/10.5281/zenodo.24654570 ; version 1.0: https://doi.org/10.5281/zenodo.24636374 ).

The views expressed are those of the author and do not necessarily represent the views of the IMF, its
Executive Board, or IMF management.

> This repository is part of my **experiments** with [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio), using different AI models ([summary of all repositories](https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md)). I choose each problem, suggest how to attack it, and guide the work step by step. I follow the main reasoning, and accept it, reject it, or suggest another way. I usually do not read every line of the texts or the code, except in specific cases. So if you ask me later about a specific line, I will most probably need to go back and read it to refresh my memory. Any errors are mine. The results are not yet peer reviewed.
