import Mathlib

/-!
# Büthe (2018), Theorem 2 — Lean formalisation of the finite-range Chebyshev-θ bound

This file (Lean 4 + Mathlib only, no other dependencies) formalises the analytic
transfer of

> J. Büthe, *An analytic method for bounding ψ(x)*, Math. Comp. 87 (2018), 1991-2009,
> DOI 10.1090/mcom/3264, arXiv:1511.02032v2 (= the published version),

and derives the finite-range statement

    ∀ t : ℝ, 10^12 ≤ t → t ≤ 10^19 → 0 ≤ t − θ(t) ∧ t − θ(t) ≤ 2·√t

## What is proved here, and what is an input

Inputs (hypotheses of the theorems below — cited, external, and *not* axioms, so the
axiom footprint of the conclusions stays clean):

* hpsi — Büthe's Theorem 2, (1.5): |x − ψ(x)| ≤ 0.94·√x for 11 < x ≤ 10^19.
* hthetaUpper — Büthe's (6.10): θ(x) ≤ ψ(x) − ψ(√x).
* hthetaLower — Büthe's (6.11) combined with the numerical estimate
  1.03883·(x^(1/3) + x^(1/5) + 2·log(x)·x^(1/13)) ≤ 0.0116·√x on [10^12, 10^19].

Proved here (Büthe's §6.1 Lemma 1, formulas (6.4) and (6.5), plus the numerical
bookkeeping that turns them into the goal statement):

* buthe_transfer_upper / buthe_transfer_lower — the ψ → θ transfer;
* buthe_goal — the goal statement above, with the constant 2 obtained from
  0.94 + 1 + 0.00094 + 0.0116 = 1.95254 ≤ 2 and the lower bound
  −0.94 + 1 − 0.00094 = 0.05906 > 0;
* every numeric comparison is proved by the kernel (norm_num / nlinarith), not asserted.

Büthe's own constants 1.95 and 0.05 (Theorem 2 (1.6)/(1.7)) are *not* reproduced
here: they require the piecewise ψ-bounds 0.81 / 0.88 / 0.94 on three ranges and the
corresponding per-range correction terms (paper §6.1).  The constant 2 of the goal
statement is the weakened form that follows from the single uniform bound (1.5).
-/

namespace ButheCert

open scoped BigOperators

/-- Normalised remainder of the Chebyshev ψ-function: R_psi(t) = (t − ψ t)/√t. -/
noncomputable def Rpsi (t : ℝ) : ℝ := (t - Chebyshev.psi t) / Real.sqrt t

/-- Normalised remainder of the Chebyshev θ-function: R_theta(t) = (t − θ t)/√t. -/
noncomputable def Rtheta (t : ℝ) : ℝ := (t - Chebyshev.theta t) / Real.sqrt t

/-! ### Numerical facts about powers of ten -/

lemma sqrt_ten_pow_12 : Real.sqrt ((10 : ℝ) ^ 12) = 1000000 := by
  have h := Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ (1000000 : ℝ))
  norm_num [h]

lemma sqrt_ten_pow_6 : Real.sqrt ((1000000 : ℝ)) = 1000 := by
  have h := Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ (1000 : ℝ))
  norm_num [h]

/-- On [10^12, ∞) the fourth root of x is at least 1000. -/
lemma sqrt_sqrt_ten_pow_12 {x : ℝ} (hx : (10 : ℝ) ^ 12 ≤ x) :
    (1000 : ℝ) ≤ Real.sqrt (Real.sqrt x) := by
  have h1 : Real.sqrt ((10 : ℝ) ^ 12) ≤ Real.sqrt x := Real.sqrt_le_sqrt hx
  have h4 : Real.sqrt (Real.sqrt ((10 : ℝ) ^ 12)) = 1000 := by
    rw [sqrt_ten_pow_12, sqrt_ten_pow_6]
  have h2 : Real.sqrt (Real.sqrt ((10 : ℝ) ^ 12)) ≤ Real.sqrt (Real.sqrt x) :=
    Real.sqrt_le_sqrt h1
  linarith

/-! ### The ψ → θ transfer (Büthe §6.1, Lemma 1) -/

/-- Mathlib's `Chebyshev.theta` is the prime log-sum over `p ≤ x`,
i.e. exactly the function that appears in the frozen platform statements
(`∑ p ∈ Finset.range (x + 1) with Nat.Prime p, Real.log ↑p`).  This pins the
definition used by `buthe_goal` down to the statement form of the research desk. -/
theorem buthe_theta_eq_sum_Icc (x : ℝ) :
    Chebyshev.theta x = ∑ p ∈ Finset.Icc 0 ⌊x⌋₊ with Nat.Prime p, Real.log (p : ℝ) :=
  Chebyshev.theta_eq_sum_Icc x

/-- **Büthe (2018) Lemma 1, (6.4)+(6.5), upper direction.**

If |x − ψ(x)| ≤ 0.94·√x on the whole range and θ(x) ≥ ψ(x) − ψ(√x) − 0.0116·√x
(Büthe's (6.11) with the numeric correction term), then
(x − θ(x))/√x ≤ 0.94 + 1 + 0.94·x^(-1/4) + 0.0116. -/
theorem buthe_transfer_upper
    (hpsi : ∀ x : ℝ, (10 : ℝ) ^ 6 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      -(94 / 100 : ℝ) ≤ Rpsi x ∧ Rpsi x ≤ 94 / 100)
    (hthetaLower : ∀ x : ℝ, (10 : ℝ) ^ 12 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      Chebyshev.psi x - Chebyshev.psi (Real.sqrt x) - (116 / 10000 : ℝ) * Real.sqrt x
        ≤ Chebyshev.theta x)
    {t : ℝ} (ht0 : (10 : ℝ) ^ 12 ≤ t) (ht1 : t ≤ (10 : ℝ) ^ 19) :
    t - Chebyshev.theta t ≤
      ((94 / 100 : ℝ) + 1 + 94 / 100000 + 116 / 10000) * Real.sqrt t := by
  have ht0'' : (0 : ℝ) < t := by positivity
  have hspos : 0 < Real.sqrt t := Real.sqrt_pos.2 ht0''
  have hupos : 0 < Real.sqrt (Real.sqrt t) := Real.sqrt_pos.2 hspos
  have hψt : t - Chebyshev.psi t = Rpsi t * Real.sqrt t := by
    have h : (t - Chebyshev.psi t) / Real.sqrt t = Rpsi t := rfl
    rw [div_eq_iff (ne_of_gt hspos)] at h
    linarith
  have hψs : Real.sqrt t - Chebyshev.psi (Real.sqrt t) =
      Rpsi (Real.sqrt t) * Real.sqrt (Real.sqrt t) := by
    have h : (Real.sqrt t - Chebyshev.psi (Real.sqrt t)) / Real.sqrt (Real.sqrt t)
        = Rpsi (Real.sqrt t) := rfl
    rw [div_eq_iff (ne_of_gt hupos)] at h
    linarith
  have hkey : Real.sqrt (Real.sqrt t) * Real.sqrt (Real.sqrt t) = Real.sqrt t := by
    simp
  have hsqrt_le : Real.sqrt t ≤ (10 : ℝ) ^ 19 := by
    have h1 : Real.sqrt t ≤ Real.sqrt ((10 : ℝ) ^ 19) := Real.sqrt_le_sqrt ht1
    have h2 : Real.sqrt ((10 : ℝ) ^ 19) ≤ (10 : ℝ) ^ 19 := by
      have h := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ (10 : ℝ) ^ 19)
      nlinarith [h]
    linarith
  have hsqrt_ge : (10 : ℝ) ^ 6 ≤ Real.sqrt t := by
    have h1 := Real.sqrt_le_sqrt ht0
    rw [sqrt_ten_pow_12] at h1
    norm_num at h1 ⊢
    exact h1
  have ht_ge : (10 : ℝ) ^ 6 ≤ t := by linarith [ht0]
  have hpsi_t := hpsi t ht_ge ht1
  have hpsi_s := hpsi (Real.sqrt t) hsqrt_ge hsqrt_le
  have hu1000 : (1000 : ℝ) ≤ Real.sqrt (Real.sqrt t) := sqrt_sqrt_ten_pow_12 ht0
  have hmul : (1000 : ℝ) * Real.sqrt (Real.sqrt t) ≤ Real.sqrt t := by
    nlinarith [hkey]
  have hA : Rpsi t * Real.sqrt t ≤ (94 / 100 : ℝ) * Real.sqrt t :=
    mul_le_mul_of_nonneg_right hpsi_t.2 (le_of_lt hspos)
  have hB : -(Rpsi (Real.sqrt t)) * Real.sqrt (Real.sqrt t)
      ≤ (94 / 100 : ℝ) * Real.sqrt (Real.sqrt t) := by
    have hneg : -(Rpsi (Real.sqrt t)) ≤ 94 / 100 := by linarith [hpsi_s.1]
    exact mul_le_mul_of_nonneg_right hneg (le_of_lt hupos)
  have hC : (94 / 100 : ℝ) * Real.sqrt (Real.sqrt t)
      ≤ (94 / 100000 : ℝ) * Real.sqrt t := by
    have h := mul_le_mul_of_nonneg_left hmul (by norm_num : (0 : ℝ) ≤ 94 / 100000)
    linarith
  have hlow := hthetaLower t ht0 ht1
  have hmain : t - Chebyshev.theta t ≤
      Rpsi t * Real.sqrt t + Real.sqrt t - Rpsi (Real.sqrt t) * Real.sqrt (Real.sqrt t)
        + (116 / 10000 : ℝ) * Real.sqrt t := by linarith [hlow, hψt, hψs]
  have hfinal : t - Chebyshev.theta t ≤
      ((94 / 100 : ℝ) + 1 + 94 / 100000 + 116 / 10000) * Real.sqrt t := by
    have h3 : -(Rpsi (Real.sqrt t)) * Real.sqrt (Real.sqrt t)
        ≤ (94 / 100000 : ℝ) * Real.sqrt t := by linarith [hB, hC]
    linarith
  exact hfinal

/-- **Büthe (2018) Lemma 1, (6.4)+(6.5), lower direction.**

With Büthe's (6.10) θ(x) ≤ ψ(x) − ψ(√x) one gets
(x − θ(x))/√x ≥ −0.94 + 1 − 0.94·x^(-1/4). -/
theorem buthe_transfer_lower
    (hpsi : ∀ x : ℝ, (10 : ℝ) ^ 6 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      -(94 / 100 : ℝ) ≤ Rpsi x ∧ Rpsi x ≤ 94 / 100)
    (hthetaUpper : ∀ x : ℝ, (10 : ℝ) ^ 6 ≤ x →
      Chebyshev.theta x ≤ Chebyshev.psi x - Chebyshev.psi (Real.sqrt x))
    {t : ℝ} (ht0 : (10 : ℝ) ^ 12 ≤ t) (ht1 : t ≤ (10 : ℝ) ^ 19) :
    (0 : ℝ) ≤ t - Chebyshev.theta t := by
  have ht0'' : (0 : ℝ) < t := by positivity
  have hspos : 0 < Real.sqrt t := Real.sqrt_pos.2 ht0''
  have hupos : 0 < Real.sqrt (Real.sqrt t) := Real.sqrt_pos.2 hspos
  have hψt : t - Chebyshev.psi t = Rpsi t * Real.sqrt t := by
    have h : (t - Chebyshev.psi t) / Real.sqrt t = Rpsi t := rfl
    rw [div_eq_iff (ne_of_gt hspos)] at h
    linarith
  have hψs : Real.sqrt t - Chebyshev.psi (Real.sqrt t) =
      Rpsi (Real.sqrt t) * Real.sqrt (Real.sqrt t) := by
    have h : (Real.sqrt t - Chebyshev.psi (Real.sqrt t)) / Real.sqrt (Real.sqrt t)
        = Rpsi (Real.sqrt t) := rfl
    rw [div_eq_iff (ne_of_gt hupos)] at h
    linarith
  have hkey : Real.sqrt (Real.sqrt t) * Real.sqrt (Real.sqrt t) = Real.sqrt t := by
    simp
  have hsqrt_le : Real.sqrt t ≤ (10 : ℝ) ^ 19 := by
    have h1 : Real.sqrt t ≤ Real.sqrt ((10 : ℝ) ^ 19) := Real.sqrt_le_sqrt ht1
    have h2 : Real.sqrt ((10 : ℝ) ^ 19) ≤ (10 : ℝ) ^ 19 := by
      have h := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ (10 : ℝ) ^ 19)
      nlinarith [h]
    linarith
  have hsqrt_ge : (10 : ℝ) ^ 6 ≤ Real.sqrt t := by
    have h1 := Real.sqrt_le_sqrt ht0
    rw [sqrt_ten_pow_12] at h1
    norm_num at h1 ⊢
    exact h1
  have ht_ge : (10 : ℝ) ^ 6 ≤ t := by linarith [ht0]
  have hpsi_t := hpsi t ht_ge ht1
  have hpsi_s := hpsi (Real.sqrt t) hsqrt_ge hsqrt_le
  have hu1000 : (1000 : ℝ) ≤ Real.sqrt (Real.sqrt t) := sqrt_sqrt_ten_pow_12 ht0
  have hmul : (1000 : ℝ) * Real.sqrt (Real.sqrt t) ≤ Real.sqrt t := by
    nlinarith [hkey]
  have hA : -(94 / 100 : ℝ) * Real.sqrt t ≤ Rpsi t * Real.sqrt t :=
    mul_le_mul_of_nonneg_right (by linarith [hpsi_t.1]) (le_of_lt hspos)
  have hB : -(94 / 100 : ℝ) * Real.sqrt (Real.sqrt t)
      ≤ -(Rpsi (Real.sqrt t)) * Real.sqrt (Real.sqrt t) := by
    have hneg : -(94 / 100 : ℝ) ≤ -(Rpsi (Real.sqrt t)) := by linarith [hpsi_s.2]
    exact mul_le_mul_of_nonneg_right hneg (le_of_lt hupos)
  have hC : -(94 / 100000 : ℝ) * Real.sqrt t
      ≤ -(94 / 100 : ℝ) * Real.sqrt (Real.sqrt t) := by
    have h := mul_le_mul_of_nonneg_left hmul (by norm_num : (0 : ℝ) ≤ 94 / 100000)
    linarith
  have hup := hthetaUpper t ht_ge
  have hmain : Rpsi t * Real.sqrt t + Real.sqrt t - Rpsi (Real.sqrt t) * Real.sqrt (Real.sqrt t)
      ≤ t - Chebyshev.theta t := by linarith [hup, hψt, hψs]
  have hbound : 0 ≤ (-(94 / 100 : ℝ) + 1 - 94 / 100000) * Real.sqrt t := by
    have hnonneg : (0 : ℝ) ≤ -(94 / 100 : ℝ) + 1 - 94 / 100000 := by norm_num
    exact mul_nonneg hnonneg (le_of_lt hspos)
  linarith

/-! ### The goal statement -/

/-- **Büthe (2018), Theorem 2, finite-range form.**

For 10^12 ≤ t ≤ 10^19 one has 0 ≤ t − θ(t) and t − θ(t) ≤ 2·√t.

This is the (weakened) consequence of Büthe's Theorem 2 (1.6)/(1.7) that the project
targets; the analytic content is entirely in the three hypotheses (Büthe's (1.5), (6.10),
(6.11)), while the transfer and all numeric comparisons are proved by the kernel. -/
theorem buthe_goal
    (hpsi : ∀ x : ℝ, (10 : ℝ) ^ 6 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      -(94 / 100 : ℝ) ≤ Rpsi x ∧ Rpsi x ≤ 94 / 100)
    (hthetaUpper : ∀ x : ℝ, (10 : ℝ) ^ 6 ≤ x →
      Chebyshev.theta x ≤ Chebyshev.psi x - Chebyshev.psi (Real.sqrt x))
    (hthetaLower : ∀ x : ℝ, (10 : ℝ) ^ 12 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      Chebyshev.psi x - Chebyshev.psi (Real.sqrt x) - (116 / 10000 : ℝ) * Real.sqrt x
        ≤ Chebyshev.theta x)
    {t : ℝ} (ht0 : (10 : ℝ) ^ 12 ≤ t) (ht1 : t ≤ (10 : ℝ) ^ 19) :
    0 ≤ t - Chebyshev.theta t ∧ t - Chebyshev.theta t ≤ 2 * Real.sqrt t := by
  have hlow : 0 ≤ t - Chebyshev.theta t := buthe_transfer_lower hpsi hthetaUpper ht0 ht1
  have hupp : t - Chebyshev.theta t ≤
      ((94 / 100 : ℝ) + 1 + 94 / 100000 + 116 / 10000) * Real.sqrt t :=
    buthe_transfer_upper hpsi hthetaLower ht0 ht1
  have hconst : ((94 / 100 : ℝ) + 1 + 94 / 100000 + 116 / 10000) ≤ 2 := by norm_num
  have hnonneg : (0 : ℝ) ≤ Real.sqrt t := by positivity
  refine ⟨hlow, ?_⟩
  calc t - Chebyshev.theta t
      ≤ ((94 / 100 : ℝ) + 1 + 94 / 100000 + 116 / 10000) * Real.sqrt t := hupp
    _ ≤ 2 * Real.sqrt t :=
        mul_le_mul_of_nonneg_right hconst hnonneg

end ButheCert
