# Büthe (2018) (1.7) — the remaining formalisation step

**Status:** specified, *not yet* formalised.  (The sibling **(1.6) is proved** in
`ButheCert/ButheConstants.lean`, compiled, axiom-clean.)

A first implementation attempt was made on 2026-12-06 and reverted (the module must
never ship half-finished); what follows is the refined specification, including the
Lean-specific pitfalls that attempt exposed.

## Goal

```lean
ButheCert.buthe_1_7 :
  ∀ x : ℝ, 10^12 ≤ x → x ≤ 10^19 → 0.05·√x < x − Chebyshev.theta x
```

## The analytic input changes

The published Lemma 1 (paper §6.1, (6.3)–(6.5), arXiv:1511.02032**v2**) reads

    (6.3)  c ≤ (x − ψ(x))/√x ≤ C                                  for x ∈ [a, b]
    (6.4)  (x − θ(x))/√x ≤ C + 1 − c·x^(−1/4) + 1.03883·(x^(1/3) + x^(1/5) + 2 log(x)·x^(1/13))/√x
    (6.5)  (x − θ(x))/√x ≥ c + 1 − (C+1)·x^(−1/4) + c·x^(−3/8)

with the proof using **both** directions of

    ψ(t) − ψ(√t) ≤ θ(t) ≤ ψ(t) − ψ(√t) + ψ(t^(1/4)).

* **(6.4)** needs only the *lower* direction ⇒ `ButheCert.transfer_upper_at` ⇒ (1.6) ✓ done.
* **(6.5)** needs the *upper* direction (the one with the extra `ψ(t^(1/4))`) ⇒ ψ is needed at
  **three** points: `x`, `√x` and `u := x^(1/4)`.

## The chain to formalise

With `v = √x`, `u = √(√x) = x^(1/4)`, `w = √u = x^(1/8)`:

    x − θ(x) ≥ (x − ψ(x)) + ψ(√x) − ψ(u)
             = A + v − B − u + C'
    A  = R_psi(x)·v          B = R_psi(√x)·u          C' = R_psi(u)·w

and with `−C ≤ R_psi ≤ C`, `u ≤ v/xmin` (from `xmin·u ≤ v`) and `w ≤ u` (needs `w ≥ 1`,
i.e. `u ≥ 1`):

    x − θ(x) ≥ −C·v + v − C·u − v/xmin − C·w
             ≥ v·(1 − C − L − 2·C·L)        with L = 1/xmin

so, per range:

| range | C | L = 1/xmin | lower bound (x−θ(x))/√x |
|---|---|---|---|
| [10^12, 32·10^12] | 0.88 | 1/1000 | 1 − 0.88 − 0.001 − 2·0.88·0.001 = **0.11724** |
| [32·10^12, 10^19] | 0.94 | 1/2000 | 1 − 0.94 − 0.0005 − 2·0.94·0.0005 = **0.05856** |

both > 0.05 ⇒ Büthe's (1.7) follows.

## Lean pitfalls found in the attempt (read these first)

1. **`Real.sqrt_le_sqrt`** takes **one** explicit argument (the inequality), both endpoints
   implicit ⇒ use it directly.
2. **`Real.le_sqrt`** takes the non-negativity hypothesis **first** and then returns an
   iff ⇒ writing `(Real.le_sqrt h).mpr …` fails with *"Invalid field mpr"* because the result
   is still a function; apply the hypothesis first.
3. **`rw [Real.le_sqrt h]` loops**: it rewrites the outer occurrence and then the inner one
   as well (the goal `1 ≤ √(√x)` became `1 ≤ x`).  Use the monotone form `Real.sqrt_le_sqrt`.
4. **Division lemmas**: `le_div_iff₀ (hc : 0 < c) : a ≤ b / c ↔ a * c ≤ b` and
   `div_le_iff₀ (hc : 0 < c) : a / c ≤ b ↔ a ≤ b * c`.
5. **Atom hygiene (the big one)**: `linarith`/`nlinarith` treat a product of two opaque terms
   as a single atom, so the *same* quantity must be written in the *same syntactic form* in
   hypothesis and goal.  `-(C) * L * Real.sqrt x` and `-(C * L * Real.sqrt x)` are **different
   atoms** ⇒ always keep the coefficients (`C`, `K`, `L`) as separate parameters and write every
   occurrence in one fixed form.
6. `nlinarith` cannot derive `w ≥ 1` from `w² ≥ 1000`; get the chain of 1's from
   `Real.sqrt_le_sqrt` monotonicity, or pass the bound in as a hypothesis.
7. Keep **no division inside any inequality** — pass `L := 1/xmin` (and `K := C/xmin` for the
   upper transfer) as separate parameters with the relation as a hypothesis (`hL : L = 1 / xmin`),
   exactly as `ButheCert.coef_ineq` and `ButheCert.transfer_upper_at` already do.

## Files

* proven part: `ButheCert/ButheConstants.lean` (`coef_ineq`, `transfer_upper_at`, `buthe_1_6`);
* this specification: `docs/buthe-1-7-spec.md`;
* the root lemmas `u_four`, `u_le_of_pow`, `u_ge_of_pow` in `ButheCert/ButheConstants.lean`
  are the ones needed for the `u ≥ xmin` bookkeeping.