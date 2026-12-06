import Mathlib
import ButheCert.ButheTheorem2

/-!
# Büthe (2018), Theorem 2 (1.6)/(1.7) — the published constants

Derives Büthe's **own** constants from the published machinery
(arXiv:1511.02032**v2** = Math. Comp. 87 (2018) 1991–2009, §6.1):

    (1.6)   x − θ(x) ≤ 1.95·√x      for 10^12 ≤ x ≤ 10^19

(The companion (1.7), x − θ(x) > 0.05·√x, is proved below as `buthe_1_7`; see
docs/buthe-1-7-spec.md.)

Büthe applies his Lemma 1 — (6.3) ⇒ (6.4)/(6.5) — three times with different
ψ-bounds (0.81 / 0.88 / 0.94).  Only the last two ranges are needed to cover
`[10^12, 10^19]`:

| range of x | ψ-bound | scaled correction term |
|---|---|---|
| [10^12, 32·10^12] | ±0.88 | 0.0112·√x |
| [32·10^12, 10^19] | ±0.94 | 0.0075·√x |

(Those two constants are the certified bounds of the correction term on the respective
ranges; see cert/buthe_correction_term.py.)

The scaled correction constants are certified bounds of
`1.03883·(x^(1/3) + x^(1/5) + 2·log(x)·x^(1/13)) ≤ const·√x` on the respective ranges,
produced by `cert/buthe_correction_term.py` (see `cert/buthe_correction_term.json`).

Arithmetic (all checked by the kernel):

* range [10^12, 32·10^12]:  0.88 + 1 + 0.88/1000 + 0.0112 = 1.89208 ≤ 1.95
* range [32·10^12, 10^19]:  0.94 + 1 + 0.94/2000 + 0.0075 = 1.94797 ≤ 1.95

For (1.7) the published (6.5), (x − θ(x))/√x ≥ c + 1 − C·x^(−1/4), gives
1 − 0.88 − 0.88/1000 = 0.11912 and 1 − 0.94 − 0.94/2000 = 0.05953.  `buthe_1_7`
is proved from the slightly weaker hypothesis θ(x) ≤ ψ(x) − ψ(√x) + ψ(x^(1/4))
(implied by (6.10) since ψ ≥ 0), which yields 0.11724 and 0.05856 — still > 0.05.
-/

namespace ButheCert

open scoped BigOperators

/-! ### Root bookkeeping: u = x^(1/4) -/

lemma u_four (x : ℝ) (hx0 : 0 ≤ x) :
    (Real.sqrt (Real.sqrt x)) ^ 4 = x := by
  have h2 : Real.sqrt (Real.sqrt x) * Real.sqrt (Real.sqrt x) = Real.sqrt x := by
    simpa [pow_two] using Real.sq_sqrt (Real.sqrt_nonneg x)
  calc (Real.sqrt (Real.sqrt x)) ^ 4 = ((Real.sqrt (Real.sqrt x)) ^ 2) ^ 2 := by ring
    _ = (Real.sqrt x) ^ 2 := by
      rw [show (Real.sqrt (Real.sqrt x)) ^ 2 = Real.sqrt (Real.sqrt x) * Real.sqrt (Real.sqrt x)
        from by ring, h2]
    _ = x := Real.sq_sqrt hx0

lemma u_le_of_pow {x a : ℝ} (_hx0 : 0 ≤ x) (ha0 : 0 ≤ a)
    (h : (Real.sqrt (Real.sqrt x)) ^ 4 ≤ a ^ 4) :
    Real.sqrt (Real.sqrt x) ≤ a := by
  have hu : 0 ≤ Real.sqrt (Real.sqrt x) := by positivity
  have hc1 : (Real.sqrt (Real.sqrt x)) ^ (4 : ℝ) = (Real.sqrt (Real.sqrt x)) ^ 4 :=
    Real.rpow_natCast _ _
  have hc2 : (a : ℝ) ^ (4 : ℝ) = a ^ 4 := Real.rpow_natCast _ _
  have hiff2 : a ^ 4 < (Real.sqrt (Real.sqrt x)) ^ 4 ↔ a < Real.sqrt (Real.sqrt x) := by
    rw [← hc1, ← hc2]
    exact Real.rpow_lt_rpow_iff ha0 hu (by norm_num : (0 : ℝ) < 4)
  by_contra hcon
  have hgt : Real.sqrt (Real.sqrt x) > a := lt_of_not_ge hcon
  have hlt : a < Real.sqrt (Real.sqrt x) := by linarith [hgt]
  exact (not_lt_of_ge h) (hiff2.mpr hlt)

lemma u_ge_of_pow {x a : ℝ} (_hx0 : 0 ≤ x) (ha0 : 0 ≤ a)
    (h : a ^ 4 ≤ (Real.sqrt (Real.sqrt x)) ^ 4) :
    a ≤ Real.sqrt (Real.sqrt x) := by
  have hu : 0 ≤ Real.sqrt (Real.sqrt x) := by positivity
  have hc1 : (Real.sqrt (Real.sqrt x)) ^ (4 : ℝ) = (Real.sqrt (Real.sqrt x)) ^ 4 :=
    Real.rpow_natCast _ _
  have hc2 : (a : ℝ) ^ (4 : ℝ) = a ^ 4 := Real.rpow_natCast _ _
  have hiff : (Real.sqrt (Real.sqrt x)) ^ 4 < a ^ 4 ↔ Real.sqrt (Real.sqrt x) < a := by
    rw [← hc1, ← hc2]
    exact Real.rpow_lt_rpow_iff hu ha0 (by norm_num : (0 : ℝ) < 4)
  by_contra hcon
  have hgt : Real.sqrt (Real.sqrt x) < a := lt_of_not_ge hcon
  exact (not_lt_of_ge h) (hiff.mpr hgt)

lemma coef_ineq {x C K xmin : ℝ} (h1 : xmin * Real.sqrt (Real.sqrt x) ≤ Real.sqrt x)
    (hC : 0 ≤ C) (hxmin0 : 0 < xmin) (hK : K = C / xmin) :
    C * Real.sqrt (Real.sqrt x) ≤ K * Real.sqrt x := by
  have hKnonneg : 0 ≤ K := by
    rw [hK]
    exact div_nonneg hC (le_of_lt hxmin0)
  have hmul := mul_le_mul_of_nonneg_left h1 hKnonneg
  have heq : K * (xmin * Real.sqrt (Real.sqrt x)) = C * Real.sqrt (Real.sqrt x) := by
    rw [hK]
    field_simp
  linarith [hmul, heq]

/-- The transfer of Büthe's Lemma 1, (6.4), at one point.

hthetaLower is Büthe's (6.11) in the scaled form θ(x) ≥ ψ(x) − ψ(√x) − corr·√x;
hpsiX / hpsiS are the ψ-bounds (6.3) at x and at √x; hu says x^(1/4) ≥ xmin, so that
x^(−1/4) ≤ 1/xmin; K is the coefficient C/xmin (kept as a separate parameter so that
no inequality carries a division). -/
theorem transfer_upper_at
    (C K corr xmin : ℝ) {x : ℝ} (hx0 : 0 < x)
    (hpsiX : -(C) ≤ Rpsi x ∧ Rpsi x ≤ C)
    (hpsiS : -(C) ≤ Rpsi (Real.sqrt x) ∧ Rpsi (Real.sqrt x) ≤ C)
    (hthetaLower : Chebyshev.psi x - Chebyshev.psi (Real.sqrt x) - corr * Real.sqrt x
      ≤ Chebyshev.theta x)
    (hu : xmin ≤ Real.sqrt (Real.sqrt x)) (hxmin0 : 0 < xmin) (hK : K = C / xmin) :
    x - Chebyshev.theta x ≤ (C + 1 + K + corr) * Real.sqrt x := by
  have hsqrtpos : 0 < Real.sqrt x := Real.sqrt_pos.2 hx0
  have hupos : 0 < Real.sqrt (Real.sqrt x) := Real.sqrt_pos.2 hsqrtpos
  have hψt : x - Chebyshev.psi x = Rpsi x * Real.sqrt x := by
    have h : (x - Chebyshev.psi x) / Real.sqrt x = Rpsi x := rfl
    rw [div_eq_iff (ne_of_gt hsqrtpos)] at h
    linarith
  have hψs : Real.sqrt x - Chebyshev.psi (Real.sqrt x) =
      Rpsi (Real.sqrt x) * Real.sqrt (Real.sqrt x) := by
    have h : (Real.sqrt x - Chebyshev.psi (Real.sqrt x)) / Real.sqrt (Real.sqrt x)
        = Rpsi (Real.sqrt x) := rfl
    rw [div_eq_iff (ne_of_gt hupos)] at h
    linarith
  have h1 : xmin * Real.sqrt (Real.sqrt x) ≤ Real.sqrt x := by
    have hsq : (Real.sqrt (Real.sqrt x)) ^ 2 = Real.sqrt x := by
      simpa only [pow_two] using Real.sq_sqrt (Real.sqrt_nonneg x)
    nlinarith [hsq]
  have hAv : Rpsi x * Real.sqrt x ≤ C * Real.sqrt x :=
    mul_le_mul_of_nonneg_right hpsiX.2 (le_of_lt hsqrtpos)
  have hBneg : -(C) * Real.sqrt (Real.sqrt x)
      ≤ Rpsi (Real.sqrt x) * Real.sqrt (Real.sqrt x) := by
    have hneg : -(C) ≤ Rpsi (Real.sqrt x) := by linarith [hpsiS.1]
    exact mul_le_mul_of_nonneg_right hneg (le_of_lt hupos)
  have hCu : C * Real.sqrt (Real.sqrt x) ≤ K * Real.sqrt x :=
    coef_ineq h1 (by linarith [hpsiX.1, hpsiX.2]) hxmin0 hK
  have hmain : x - Chebyshev.theta x ≤
      Rpsi x * Real.sqrt x + Real.sqrt x - Rpsi (Real.sqrt x) * Real.sqrt (Real.sqrt x)
        + corr * Real.sqrt x := by linarith [hthetaLower, hψt, hψs]
  have hnorm : (C + 1 + K + corr) * Real.sqrt x
      = C * Real.sqrt x + Real.sqrt x + K * Real.sqrt x + corr * Real.sqrt x := by ring
  rw [hnorm]
  linarith [hAv, hBneg, hCu, hmain]

/-! ### Büthe's constants (1.6) and (1.7) on [10^12, 10^19] -/

/-- **Büthe (2018), Theorem 2, (1.6):** x − θ(x) ≤ 1.95·√x for 10^12 ≤ x ≤ 10^19.

Conditional on the ψ-bounds (hpsi88 / hpsi94) and on (6.11) with the certified
correction constants (hthetaLowerB / hthetaLowerC); the transfer itself is (6.4). -/
theorem buthe_1_6
    (hpsi88 : ∀ x : ℝ, (10 : ℝ) ^ 2 ≤ x → x ≤ 32000000000000 →
      -(88 / 100 : ℝ) ≤ Rpsi x ∧ Rpsi x ≤ 88 / 100)
    (hpsi94 : ∀ x : ℝ, (10 : ℝ) ^ 2 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      -(94 / 100 : ℝ) ≤ Rpsi x ∧ Rpsi x ≤ 94 / 100)
    (hthetaLowerB : ∀ x : ℝ, (10 : ℝ) ^ 12 ≤ x → x ≤ 32000000000000 →
      Chebyshev.psi x - Chebyshev.psi (Real.sqrt x) - (112 / 10000 : ℝ) * Real.sqrt x
        ≤ Chebyshev.theta x)
    (hthetaLowerC : ∀ x : ℝ, (10 : ℝ) ^ 12 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      Chebyshev.psi x - Chebyshev.psi (Real.sqrt x) - (75 / 10000 : ℝ) * Real.sqrt x
        ≤ Chebyshev.theta x)
    {x : ℝ} (hx : (10 : ℝ) ^ 12 ≤ x) (hx19 : x ≤ (10 : ℝ) ^ 19) :
    x - Chebyshev.theta x ≤ (195 / 100 : ℝ) * Real.sqrt x := by
  have hx0 : (0 : ℝ) < x := by
    have h : (0 : ℝ) < (10 : ℝ) ^ 12 := by positivity
    linarith
  have hsqrtpos : 0 < Real.sqrt x := Real.sqrt_pos.2 hx0
  have hu4 : (Real.sqrt (Real.sqrt x)) ^ 4 = x := u_four x (le_of_lt hx0)
  have hpow1000 : (1000 : ℝ) ^ 4 = (10 : ℝ) ^ 12 := by norm_num
  have hpow2000 : (2000 : ℝ) ^ 4 ≤ (32000000000000 : ℝ) := by norm_num
  have hsqrt_ge : (10 : ℝ) ^ 6 ≤ Real.sqrt x := by
    have h1 := Real.sqrt_le_sqrt hx
    rw [sqrt_ten_pow_12] at h1
    norm_num at h1
    linarith
  have hsqrt_ge2 : (10 : ℝ) ^ 2 ≤ Real.sqrt x := by linarith [hsqrt_ge]
  by_cases hsplit : x ≤ 32000000000000
  · have hu : (1000 : ℝ) ≤ Real.sqrt (Real.sqrt x) := by
      refine u_ge_of_pow (le_of_lt hx0) (by norm_num) ?_
      nlinarith [hpow1000, hu4, hx]
    have hsqrt_le : Real.sqrt x ≤ 32000000000000 := by
      have h1 : Real.sqrt x ≤ Real.sqrt 32000000000000 := Real.sqrt_le_sqrt hsplit
      have h2 : Real.sqrt 32000000000000 ≤ 32000000000000 := by
        have h := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 32000000000000)
        nlinarith [h]
      linarith
    have hpsiX := hpsi88 x (by nlinarith [hx]) hsplit
    have hpsiS := hpsi88 (Real.sqrt x) hsqrt_ge2 hsqrt_le
    have hlow := hthetaLowerB x hx hsplit
    have h := transfer_upper_at (88 / 100) ((88 / 100) / 1000) (112 / 10000) 1000 hx0
      hpsiX hpsiS hlow hu (by norm_num) (by norm_num)
    have hnum : ((88 / 100 : ℝ) + 1 + (88 / 100) / 1000 + 112 / 10000) ≤ 195 / 100 := by
      norm_num
    have hnonneg : (0 : ℝ) ≤ Real.sqrt x := le_of_lt hsqrtpos
    calc x - Chebyshev.theta x
        ≤ ((88 / 100 : ℝ) + 1 + (88 / 100) / 1000 + 112 / 10000) * Real.sqrt x := h
      _ ≤ (195 / 100 : ℝ) * Real.sqrt x :=
          mul_le_mul_of_nonneg_right hnum hnonneg
  · have hu : (2000 : ℝ) ≤ Real.sqrt (Real.sqrt x) := by
      refine u_ge_of_pow (le_of_lt hx0) (by norm_num) ?_
      nlinarith [hpow2000, hu4, hsplit]
    have hsqrt_le : Real.sqrt x ≤ (10 : ℝ) ^ 19 := by
      have h1 : Real.sqrt x ≤ Real.sqrt ((10 : ℝ) ^ 19) := Real.sqrt_le_sqrt hx19
      have h2 : Real.sqrt ((10 : ℝ) ^ 19) ≤ (10 : ℝ) ^ 19 := by
        have h := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ (10 : ℝ) ^ 19)
        nlinarith [h]
      linarith
    have hpsiX := hpsi94 x (by nlinarith [hx]) hx19
    have hpsiS := hpsi94 (Real.sqrt x) hsqrt_ge2 hsqrt_le
    have hlow := hthetaLowerC x hx hx19
    have h := transfer_upper_at (94 / 100) ((94 / 100) / 2000) (75 / 10000) 2000 hx0
      hpsiX hpsiS hlow hu (by norm_num) (by norm_num)
    have hnum : ((94 / 100 : ℝ) + 1 + (94 / 100) / 2000 + 75 / 10000) ≤ 195 / 100 := by
      norm_num
    have hnonneg : (0 : ℝ) ≤ Real.sqrt x := le_of_lt hsqrtpos
    calc x - Chebyshev.theta x
        ≤ ((94 / 100 : ℝ) + 1 + (94 / 100) / 2000 + 75 / 10000) * Real.sqrt x := h
      _ ≤ (195 / 100 : ℝ) * Real.sqrt x :=
          mul_le_mul_of_nonneg_right hnum hnonneg

/-! ### Büthe's lower bound (1.7) -/

/-- A lower-bound transfer for (1.7), at one point.

The published (6.5) is  (x − θ(x))/√x ≥ c + 1 − C·x^(−1/4),  and it follows from
Büthe's (6.10),  θ(x) ≤ ψ(x) − ψ(√x),  together with (6.3) at x and at √x.

This lemma proves the slightly weaker variant obtained from the hypothesis

    θ(x) ≤ ψ(x) − ψ(√x) + ψ(x^(1/4)),

which is implied by (6.10) because ψ ≥ 0.  ψ is then needed at x, at √x and at
u := x^(1/4);  with w := x^(1/8) we get ψ(u) = u − R_psi(u)·w.  L is 1/xmin
(a separate parameter so that no inequality carries a division). -/
theorem transfer_lower_at
    (C L xmin : ℝ) {x : ℝ} (hx0 : 0 < x) (hx1 : 1 ≤ x)
    (hpsiX : -(C) ≤ Rpsi x ∧ Rpsi x ≤ C)
    (hpsiS : -(C) ≤ Rpsi (Real.sqrt x) ∧ Rpsi (Real.sqrt x) ≤ C)
    (hpsiU : -(C) ≤ Rpsi (Real.sqrt (Real.sqrt x))
      ∧ Rpsi (Real.sqrt (Real.sqrt x)) ≤ C)
    (hthetaUpper : Chebyshev.theta x ≤ Chebyshev.psi x - Chebyshev.psi (Real.sqrt x)
        + Chebyshev.psi (Real.sqrt (Real.sqrt x)))
    (hu : xmin ≤ Real.sqrt (Real.sqrt x)) (hxmin0 : 0 < xmin) (hL : L = 1 / xmin) :
    Real.sqrt x - C * Real.sqrt x - L * Real.sqrt x - 2 * C * L * Real.sqrt x
      ≤ x - Chebyshev.theta x := by
  have hsqrtpos : 0 < Real.sqrt x := Real.sqrt_pos.2 hx0
  have hupos : 0 < Real.sqrt (Real.sqrt x) := Real.sqrt_pos.2 hsqrtpos
  have hwpos : 0 < Real.sqrt (Real.sqrt (Real.sqrt x)) := Real.sqrt_pos.2 hupos
  have hC : 0 ≤ C := by linarith [hpsiX.1, hpsiX.2]
  -- the three ψ-identities
  have hψt : x - Chebyshev.psi x = Rpsi x * Real.sqrt x := by
    have h : (x - Chebyshev.psi x) / Real.sqrt x = Rpsi x := rfl
    rw [div_eq_iff (ne_of_gt hsqrtpos)] at h
    linarith
  have hψs : Real.sqrt x - Chebyshev.psi (Real.sqrt x) =
      Rpsi (Real.sqrt x) * Real.sqrt (Real.sqrt x) := by
    have h : (Real.sqrt x - Chebyshev.psi (Real.sqrt x)) / Real.sqrt (Real.sqrt x)
        = Rpsi (Real.sqrt x) := rfl
    rw [div_eq_iff (ne_of_gt hupos)] at h
    linarith
  have hψu : Real.sqrt (Real.sqrt x) - Chebyshev.psi (Real.sqrt (Real.sqrt x)) =
      Rpsi (Real.sqrt (Real.sqrt x)) * Real.sqrt (Real.sqrt (Real.sqrt x)) := by
    have h : (Real.sqrt (Real.sqrt x) - Chebyshev.psi (Real.sqrt (Real.sqrt x)))
        / Real.sqrt (Real.sqrt (Real.sqrt x)) = Rpsi (Real.sqrt (Real.sqrt x)) := rfl
    rw [div_eq_iff (ne_of_gt hwpos)] at h
    linarith
  -- u ≥ xmin gives u ≤ L·√x
  have h1 : xmin * Real.sqrt (Real.sqrt x) ≤ Real.sqrt x := by
    have hsq : (Real.sqrt (Real.sqrt x)) ^ 2 = Real.sqrt x := by
      simpa only [pow_two] using Real.sq_sqrt (Real.sqrt_nonneg x)
    nlinarith [hsq]
  have h2 : Real.sqrt (Real.sqrt x) ≤ Real.sqrt x / xmin := by
    have h3 : Real.sqrt (Real.sqrt x) * xmin ≤ Real.sqrt x := by
      simpa [mul_comm] using h1
    exact (le_div_iff₀ hxmin0).mpr h3
  have hUbound : Real.sqrt (Real.sqrt x) ≤ L * Real.sqrt x := by
    have heq : L * Real.sqrt x = Real.sqrt x / xmin := by
      rw [hL]
      field_simp [ne_of_gt hxmin0]
    rw [heq]
    exact h2
  -- w ≤ u (w ≥ 1 and w² = u)
  have hw1 : (1 : ℝ) ≤ Real.sqrt (Real.sqrt (Real.sqrt x)) := by
    have hu1 : (1 : ℝ) ≤ Real.sqrt x := by
      have h := Real.sqrt_le_sqrt hx1
      norm_num at h ⊢
      exact h
    have hu2 : (1 : ℝ) ≤ Real.sqrt (Real.sqrt x) := by
      have h := Real.sqrt_le_sqrt hu1
      norm_num at h ⊢
      exact h
    have h := Real.sqrt_le_sqrt hu2
    norm_num at h ⊢
    exact h
  have hw_le_u : Real.sqrt (Real.sqrt (Real.sqrt x)) ≤ Real.sqrt (Real.sqrt x) := by
    have hsq : (Real.sqrt (Real.sqrt (Real.sqrt x))) ^ 2 = Real.sqrt (Real.sqrt x) := by
      simpa only [pow_two] using Real.sq_sqrt (Real.sqrt_nonneg (Real.sqrt x))
    nlinarith [hsq, hw1]
  have hWbound : Real.sqrt (Real.sqrt (Real.sqrt x)) ≤ L * Real.sqrt x :=
    le_trans hw_le_u hUbound
  -- the four contributions, written in the atom form of the goal
  have hA : 0 ≤ Rpsi x * Real.sqrt x + C * Real.sqrt x := by
    have h1 : 0 ≤ (Rpsi x + C) * Real.sqrt x := by
      exact mul_nonneg (by linarith [hpsiX.1]) (le_of_lt hsqrtpos)
    nlinarith [h1]
  have hB : 0 ≤ C * L * Real.sqrt x
      - Rpsi (Real.sqrt x) * Real.sqrt (Real.sqrt x) := by
    have h1 : 0 ≤ (C - Rpsi (Real.sqrt x)) * Real.sqrt (Real.sqrt x) := by
      exact mul_nonneg (by linarith [hpsiS.2]) (le_of_lt hupos)
    have h2 : C * Real.sqrt (Real.sqrt x) ≤ C * L * Real.sqrt x := by
      have h := mul_le_mul_of_nonneg_left hUbound hC
      nlinarith [h]
    nlinarith [h1, h2]
  have hU : 0 ≤ L * Real.sqrt x - Real.sqrt (Real.sqrt x) := by
    nlinarith [hUbound]
  have hW : 0 ≤ C * L * Real.sqrt x
      + Rpsi (Real.sqrt (Real.sqrt x)) * Real.sqrt (Real.sqrt (Real.sqrt x)) := by
    have h1 : 0 ≤ (Rpsi (Real.sqrt (Real.sqrt x)) + C)
        * Real.sqrt (Real.sqrt (Real.sqrt x)) := by
      exact mul_nonneg (by linarith [hpsiU.1]) (le_of_lt hwpos)
    have h2 : C * Real.sqrt (Real.sqrt (Real.sqrt x)) ≤ C * L * Real.sqrt x := by
      have h := mul_le_mul_of_nonneg_left hWbound hC
      nlinarith [h]
    nlinarith [h1, h2]
  -- the transfer itself
  have hmain : Rpsi x * Real.sqrt x + Real.sqrt x
      - Rpsi (Real.sqrt x) * Real.sqrt (Real.sqrt x)
      - Real.sqrt (Real.sqrt x)
      + Rpsi (Real.sqrt (Real.sqrt x)) * Real.sqrt (Real.sqrt (Real.sqrt x))
      ≤ x - Chebyshev.theta x := by nlinarith [hthetaUpper, hψt, hψs, hψu]
  nlinarith [hA, hB, hU, hW, hmain]

/-- **Büthe (2018), Theorem 2, (1.7):** x − θ(x) > 0.05·√x for 10^12 ≤ x ≤ 10^19. -/
theorem buthe_1_7
    (hpsi88 : ∀ x : ℝ, (10 : ℝ) ^ 2 ≤ x → x ≤ 32000000000000 →
      -(88 / 100 : ℝ) ≤ Rpsi x ∧ Rpsi x ≤ 88 / 100)
    (hpsi94 : ∀ x : ℝ, (10 : ℝ) ^ 2 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      -(94 / 100 : ℝ) ≤ Rpsi x ∧ Rpsi x ≤ 94 / 100)
    (hthetaUpper : ∀ x : ℝ, (10 : ℝ) ^ 2 ≤ x → x ≤ (10 : ℝ) ^ 19 →
      Chebyshev.theta x ≤ Chebyshev.psi x - Chebyshev.psi (Real.sqrt x)
        + Chebyshev.psi (Real.sqrt (Real.sqrt x)))
    {x : ℝ} (hx : (10 : ℝ) ^ 12 ≤ x) (hx19 : x ≤ (10 : ℝ) ^ 19) :
    (1 / 20 : ℝ) * Real.sqrt x < x - Chebyshev.theta x := by
  have hx0 : (0 : ℝ) < x := by
    have h : (0 : ℝ) < (10 : ℝ) ^ 12 := by positivity
    linarith
  have hsqrtpos : 0 < Real.sqrt x := Real.sqrt_pos.2 hx0
  have hu4 : (Real.sqrt (Real.sqrt x)) ^ 4 = x := u_four x (le_of_lt hx0)
  have hpow1000 : (1000 : ℝ) ^ 4 = (10 : ℝ) ^ 12 := by norm_num
  have hpow2000 : (2000 : ℝ) ^ 4 ≤ (32000000000000 : ℝ) := by norm_num
  have hsqrt_ge : (10 : ℝ) ^ 6 ≤ Real.sqrt x := by
    have h1 := Real.sqrt_le_sqrt hx
    rw [sqrt_ten_pow_12] at h1
    norm_num at h1
    linarith
  have hsqrt_ge2 : (10 : ℝ) ^ 2 ≤ Real.sqrt x := by linarith [hsqrt_ge]
  by_cases hsplit : x ≤ 32000000000000
  · have hu : (1000 : ℝ) ≤ Real.sqrt (Real.sqrt x) := by
      refine u_ge_of_pow (le_of_lt hx0) (by norm_num) ?_
      nlinarith [hpow1000, hu4, hx]
    have hsqrt_le : Real.sqrt x ≤ 32000000000000 := by
      have h1 : Real.sqrt x ≤ Real.sqrt 32000000000000 := Real.sqrt_le_sqrt hsplit
      have h2 : Real.sqrt 32000000000000 ≤ 32000000000000 := by
        have h := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 32000000000000)
        nlinarith [h]
      linarith
    have hpsiX := hpsi88 x (by nlinarith [hx]) hsplit
    have hpsiS := hpsi88 (Real.sqrt x) hsqrt_ge2 hsqrt_le
    have hu_le : Real.sqrt (Real.sqrt x) ≤ 32000000000000 := by
      have h := Real.sqrt_le_sqrt hsqrt_le
      have h2 : Real.sqrt 32000000000000 ≤ 32000000000000 := by
        have h := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 32000000000000)
        nlinarith [h]
      linarith
    have hpsiU := hpsi88 (Real.sqrt (Real.sqrt x)) (by nlinarith [hu]) hu_le
    have h := transfer_lower_at (88 / 100) (1 / 1000) 1000 hx0 (by nlinarith [hx])
      hpsiX hpsiS hpsiU (hthetaUpper x (by nlinarith [hx]) hx19)
      hu (by norm_num) (by norm_num)
    have hnum : 0 ≤ (1 - (88 / 100 : ℝ) - 1 / 1000
        - 2 * (88 / 100) * (1 / 1000)) - 1 / 20 := by norm_num
    nlinarith
  · have hu : (2000 : ℝ) ≤ Real.sqrt (Real.sqrt x) := by
      refine u_ge_of_pow (le_of_lt hx0) (by norm_num) ?_
      nlinarith [hpow2000, hu4, hsplit]
    have hsqrt_le : Real.sqrt x ≤ (10 : ℝ) ^ 19 := by
      have h1 : Real.sqrt x ≤ Real.sqrt ((10 : ℝ) ^ 19) := Real.sqrt_le_sqrt hx19
      have h2 : Real.sqrt ((10 : ℝ) ^ 19) ≤ (10 : ℝ) ^ 19 := by
        have h := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ (10 : ℝ) ^ 19)
        nlinarith [h]
      linarith
    have hpsiX := hpsi94 x (by nlinarith [hx]) hx19
    have hpsiS := hpsi94 (Real.sqrt x) hsqrt_ge2 hsqrt_le
    have hu_le : Real.sqrt (Real.sqrt x) ≤ (10 : ℝ) ^ 19 := by
      have h := Real.sqrt_le_sqrt hsqrt_le
      have h2 : Real.sqrt ((10 : ℝ) ^ 19) ≤ (10 : ℝ) ^ 19 := by
        have hsq := Real.sq_sqrt (by positivity : (0 : ℝ) ≤ (10 : ℝ) ^ 19)
        nlinarith [hsq]
      linarith
    have hpsiU := hpsi94 (Real.sqrt (Real.sqrt x)) (by nlinarith [hu]) hu_le
    have h := transfer_lower_at (94 / 100) (1 / 2000) 2000 hx0 (by nlinarith [hx])
      hpsiX hpsiS hpsiU (hthetaUpper x (by nlinarith [hx]) hx19)
      hu (by norm_num) (by norm_num)
    have hnum : 0 ≤ (1 - (94 / 100 : ℝ) - 1 / 2000
        - 2 * (94 / 100) * (1 / 2000)) - 1 / 20 := by norm_num
    nlinarith
end ButheCert
