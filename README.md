# grh-lean-reading-summary

A condensed LaTeX summary of *A reading of the Lean proof of the Generalized Riemann Hypothesis
for Dirichlet L-functions* (`paper/GRH-reading.pdf` in
[gmailbob/verify-RH-Lean](https://github.com/gmailbob/verify-RH-Lean), 145 pages). That text
explains, in ordinary mathematics, the Lean 4 proof published in
[lsernau/grh-lean](https://github.com/lsernau/grh-lean).

- [`grh-summary.pdf`](grh-summary.pdf): the summary, 11 pages
- [`grh-summary.tex`](grh-summary.tex): its source

## What is in it

- The theorems proved: GRH for Dirichlet L-functions in the half-plane form, zeros on the
  critical line, and RH.
- The strategy on one page, with a diagram of how the proof fits together.
- Part 1, the reduction: a one-sided criterion (Landau type), admissible data, prime sums, heights
  and twisted lattices, the main inequality `m·rem ≤ fa·log⁵ b`, and the derivation of GRH.
- Parts 2–4: how Theorems A (upper bound), B (spanning) and C (lower bound) are proved. The
  statements are given with proof sketches.
- Results from the literature are **only stated**, with the sources the Lean code names. They are
  collected as numbered Facts in one section.

## Notes on possible applications

The first two notes test whether pieces of the proof carry over to Ramanujan-style questions; both
conclusions are negative, with reasons. The third collects exact formulas.

- [`notes/theta-jets-note.pdf`](notes/theta-jets-note.pdf): divisibility of jets of CM theta
  functions at non-split primes (Katz's rate, the count, sharpness), and why it does not bear on
  the 1103 supercongruence modulo p⁴.
- [`notes/colength-note.pdf`](notes/colength-note.pdf): the colength calculus and the
  elementary-divisor theorem for a scaled Hecke operator, tested against the Ramanujan–Watson–Atkin
  partition congruences.
- [`notes/exact-formulas.pdf`](notes/exact-formulas.pdf): ten exact formulas from the proof, each
  stated so it can be read on its own and given a complete proof (the inert-prime Euler product, the
  Laplace transform of the remainder, Legendre minus Lubin–Tate, the local identity linking theta-jet
  divisibility to the prime sum, Behrend's sphere identity, and others).

Two audited notes extract standalone results in analytic number theory, with complete proofs
(apart from one cited zero-density input) and numerical checks in
[`notes/verification/`](notes/verification):

- [`notes/one-sided-criterion.pdf`](notes/one-sided-criterion.pdf): a one-sided prime-sum
  criterion. Take the primes 1 mod q, weighted by 1 − (p/d). If their smoothed remainder is at
  most x^(β−1) for every prime d in a class, then no L-function mod q vanishes in Re s > β.
  Conversely, GRH gives this bound for every β > 1/2. The proof is Landau's theorem plus a choice of
  d made after the zero. `check_one_sided.py` computes the remainder to 10⁷ for q = 8 and five values
  of d, with the constant computed independently.
- [`notes/spanning-note.pdf`](notes/spanning-note.pdf): second moments imply spreading, and a few
  translates span almost everything; plus a character-sum bound for how often det(A₁ᵀπ(s)A₀)
  vanishes. `check_spanning.py` checks the bound exactly over GL₂(F₃), GL₂(F₅) and their SL₂.

## Status: please read

This summary is an exposition, not a verification.

- Correctness rests on the Lean kernel and the independent proof checkers, not on any prose. See
  `REPORT.md` in gmailbob/verify-RH-Lean.
- The source text was drafted by Claude (Anthropic) from the Lean code and has not been refereed.
  This summary condenses it further and was also prepared with Claude.
- Nobody has compared the Facts with their cited sources. The Lean versions are often weaker than
  the literature.
- The source gives 84 steps only as a statement plus a Lean name.
- Most constants are dropped and some hypotheses are simplified here. For exact statements, use
  the source text and the Lean code.

## Build

```sh
latexmk -pdf grh-summary.tex
```

This needs a standard TeX Live install (amsart, tikz, enumitem, booktabs, hyperref, xurl).
