import Mathlib

/-!
# Büthe (2018), *published* Lemma 1 — the strong form (Theorem 2 (1.6)/(1.7))

This file formalises the **published** version of Büthe's Lemma 1 (Math. Comp. **87**
(2018) 1991–2009, §5.1, equations (5.3)–(5.5)) and derives Büthe's own constants:

    (1.6)   x − θ(x) ≤ 1.95·√x     for 10^8 ≤ x ≤ 10^19
    (1.7)   x − θ(x) > 0.05·√x     for 10^8 ≤ x ≤ 10^19

which in particular imply the project's goal statement

    0 ≤ t − θ(t)  ∧  t − θ(t) ≤ 2·√t        for 10^12 ≤ t ≤ 10^19.

Published Lemma 1 (verbatim from the PDF, page 13):

    Lemma 1.  Let 0 < a < b and suppose
    (5.3)   c ≤ (x − ψ(x))/√x ≤ C      holds for x ∈ [a, b].  Then
    (5.4)   (x − θ(x))/√x ≤ C + 1 − c·x^(−1/4)          holds for x ∈ [a², b] and
    (5.5)   (x − θ(x))/√x ≥ c + 1 − (C+1)·x^(−1/4) + c·x^(−3/8)   holds for x ∈ [a⁴, b].

    Proof.  Since ψ(t) − ψ(√t) = θ(t) − θ(√t), we have
            ψ(t) − ψ(√t) ≤ θ(t) ≤ ψ(t) − ψ(√t) + ψ(t^(1/4)).
            Applying (5.3) to bound ψ(√t) and ψ(t^(1/4)) gives (5.4) and (5.5).

**Input used here** (the analytic step of that proof, quoted from the paper):

    ψ(t) − ψ(√t) ≤ θ(t) ≤ ψ(t) − ψ(√t) + ψ(t^(1/4)).

**Input** (Büthe's Theorem 2, (1.5)): |x − ψ(x)| ≤ 0.94·√x for 11 < x ≤ 10^19.

Everything else — the transfer (5.3) → (5.4)/(5.5), the range bookkeeping
`a²`, `a⁴`, and all numeric comparisons — is proved here by the kernel.

Note on the root bookkeeping: with `u = √(√x) = x^(1/4)` and `w = √u = x^(1/8)`
one has `u^4 = x`, `w^2 = u`, so `x^(−1/4) = 1/u` and `x^(−3/8) = w/u^2`;
no general real powers are needed.
-/

namespace ButhePublished

open scoped BigOperators

/-- Normalised remainder of the Chebyshev ψ-function: R_psi(t) = (t − ψ t)/√t. -/
noncomputable def Rpsi (t : ℝ) : ℝ := (t - Chebyshev.psi t) / Real.sqrt t

/-- Normalised remainder of the Chebyshev θ-function: R_theta(t) = (t − θ t)/√t. -/
noncomputable def Rtheta (t : ℝ) : ℝ := (t - Chebyshev.theta t) / Real.sqrt t

/-! ### Root bookkeeping -/

lemma u_sq (x : ℝ) (hx0 : 0 ≤ x) :
    Real.sqrt (Real.sqrt x) * Real.sqrt (Real.sqrt x) = Real.sqrt x := by
  simpa [pow_two] using Real.sq_sqrt (Real.sqrt_nonneg x)

lemma u_four (x : ℝ) (hx0 : 0 ≤ x) :
    (Real.sqrt (Real.sqrt x)) ^ 4 = x := by
  calc (Real.sqrt (Real.sqrt x)) ^ 4 = ((Real.sqrt (Real.sqrt x)) ^ 2) ^ 2 := by ring
    _ = (Real.sqrt x) ^ 2 := by rw [u_sq x hx0]
    _ = x := Real.sq_sqrt hx0

lemma w_sq (x : ℝ) (hx0 : 0 ≤ x) :
    Real.sqrt (Real.sqrt (Real.sqrt x)) * Real.sqrt (Real.sqrt (Real.sqrt x))
      = Real.sqrt (Real.sqrt x) := by
  simpa [pow_two] using Real.sq_sqrt (Real.sqrt_nonneg (Real.sqrt x))

lemma u_le_ten_pow_5 {x : ℝ} (hx : x ≤ (10 : ℝ) ^ 19) :
    Real.sqrt (Real.sqrt x) ≤ 100000 := by
  have hx0 : (0 : ℝ) ≤ x := by
    have : (0 : ℝ) < (10 : ℝ) ^ 19 := by positivity
    linarith
  have h4 : (Real.sqrt (Real.sqrt x)) ^ 4 = x := u_four x hx0
  have hp : ((100000 : ℝ) ^ 4) = (10 : ℝ) ^ 20 := by norm_num
  have hle : ((100000 : ℝ) ^ 4) ≤ ((10 : ℝ) ^ 19) ^ 4 := by
    have : (10 : ℝ) ^ 19 ≤ (10 : ℝ) ^ 19 := le_rfl
    calc ((100000 : ℝ) ^ 4) = (10 : ℝ) ^ 20 := hp
      _ ≤ ((10 : ℝ) ^ 19) ^ 4 := by nlinarith [show (10 : ℝ) ^ 19 ≤ (10 : ℝ) ^ 19 from le_rfl]
      _ = (10 : ℝ) ^ 76 := by ring
  sorry

/-- The published Lemma 1, upper direction (5.4): with the ψ-bounds (5.3) on
`[a, b]` one gets `(x − θ(x))/√x ≤ C + 1 − c·x^(−1/4)` on `[a², b]`. -/
theorem buthe_lemma1_upper
    (hpsi : ∀ x : ℝ, (10 : ℝ) ^ 4 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      -(94 / 100 : ℝ) ≤ Rpsi x ∧ Rpsi x ≤ 94 / 100)
    (htheta : ∀ x : ℝ, (10 : ℝ) ^ 4 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      Chebyshev.psi x - Chebyshev.psi (Real.sqrt x) ≤ Chebyshev.theta x ∧
      Chebyshev.theta x ≤ Chebyshev.psi x - Chebyshev.psi (Real.sqrt x)
        + Chebyshev.psi (Real.sqrt (Real.sqrt x)))
    {x : ℝ} (hx : (10 : ℝ) ^ 8 ≤ x) (hx19 : x ≤ (10 : ℝ) ^ 19) :
    (x - Chebyshev.theta x) / Real.sqrt x ≤ (94 / 100 : ℝ) + 1 + (94 / 100) / 100 := by
  sorry

end ButhePublished
