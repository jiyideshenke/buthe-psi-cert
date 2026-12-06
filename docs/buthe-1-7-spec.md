# Büthe (2018) (1.7) — the remaining formalisation step

**Status:** specified, not yet formalised (the sibling **(1.6) is proved** in
`ButheCert/ButheConstants.lean`, compiled and axiom-clean).

## Goal

```lean
ButheCert.buthe_1_7 :
  ∀ x : ℝ, 10^12 ≤ x → x ≤ 10^19 → 0.05·√x < x − Chebyshev.theta x
```

## Why the upper bound is easier

Büthe's published Lemma 1 (paper §6.1, equations (6.3)–(6.5), arXiv:1511.02032**v2**) reads

    (6.3)  c ≤ (x − ψ(x))/√x ≤ C                      for x ∈ [a, b]
    (6.4)  (x − θ(x))/√x ≤ C + 1 − c·x^(−1/4) + 1.03883·(x^(1/3) + x^(1/5) + 2 log(x)·x^(1/13))/√x
    (6.5)  (x − θ(x))/√x ≥ c + 1 − (C+1)·x^(−1/4) + c·x^(−3/8)

and the analytic input of the proof is

    ψ(t) − ψ(√t) ≤ θ(t) ≤ ψ(t) − ψ(√t) + ψ(t^(1/4)).

**(6.4)** only needs the upper bound on θ, hence only ψ(√t) — that is what
`ButheCert.transfer_upper_at` implements, and it yields Büthe's (1.6) with the
constant **1.95** ✓ (proved).

**(6.5)** needs the *other* direction, θ(t) ≤ ψ(t) − ψ(√t) + ψ(t^(1/4)), and the
extra `ψ(t^(1/4))` term is what produces the additional `c·x^(−3/8)` in (6.5).
So the lower bound needs one more numeric estimate than the upper one.

## The extra numeric step that is missing

With `u = x^(1/4)` and `w = x^(1/8)` (so `u^4 = x`, `w^2 = u`), the (6.5) chain is

    x − θ(x) ≥ (x − ψ(x)) + ψ(√x) − ψ(u)
             = R_psi(x)·√x + √x − R_psi(√x)·u − u + R_psi(u)·w

and with the ψ-bounds `−C ≤ R_psi ≤ C`:

    x − θ(x) ≥ (1 − C)·√x − (C+1)·u + C·w·(−1)   … i.e.  ≥ (1 − C)·√x − (C+1)·u − C·w

so that with `u ≥ xmin` (hence `u ≤ √x/xmin`) and `w ≤ ?`:

    (x − θ(x))/√x ≥ 1 − C − (C+1)/xmin − C·(w/√x)
                  = 1 − C − (C+1)/xmin − C·x^(−3/8).

The remaining estimate is a rational upper bound on `x^(−3/8) = w/(u·√x)` on the two
ranges, e.g.

| range | xmin | needed bound on x^(−3/8) |
|---|---|---|
| [10^12, 32·10^12] | 1000 | ≤ 1/10^6   (from u ≥ 1000 and w ≤ √u ⇒ u·w ≤ 1000·√1000) |
| [32·10^12, 10^19] | 2000 | ≤ 1/10^6   (u ≥ 2000 ⇒ u·w ≤ 2000·√2000 < 10^6) |

which then gives

* range B: 1 − 0.88 − 1.88/1000 − 0.88/10^6 = 0.1181192 > 0.05 ✓
* range C: 1 − 0.94 − 1.94/2000 − 0.94/10^6 = 0.0590291 > 0.05 ✓

so Büthe's (1.7) constant 0.05 follows.

## Implementation sketch (mirror of the upper bound)

1. add a lemma `u_le_v` giving `w ≤ √(v/xmin)` from `u ≥ xmin` (using `w^2 = u`);
2. state the lower transfer with an extra parameter `L` for the bound on `x^(−3/8)`;
3. combine with the same `coef_ineq` machinery used by `transfer_upper_at`;
4. the two range instantiations above give `0.05·√x < x − θ x` by `norm_num`.

The file `ButheCert/ButheConstants.lean` already contains the root lemmas
(`u_four`, `u_le_of_pow`, `u_ge_of_pow`) and the coefficient lemma (`coef_ineq`)
needed for this.
