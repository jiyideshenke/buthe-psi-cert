import ButheCert.ButheTable1

namespace PsiLowerReduction

/-- The remaining Büthe rows once `0.94` is verified through `10^12`. -/
def butheTailRows1e12 : List ButheRow := butheRowsTail.drop 6

theorem butheTailRows1e12_chain : butheTailRows1e12.IsChain ButheOverlap := by
  decide +kernel

theorem butheTailRows1e12_card : butheTailRows1e12.length = 24 := by
  decide +kernel

theorem butheTailRows1e12_mHi_le_94 : ∀ r ∈ butheTailRows1e12, r.mHi ≤ 94 := by
  have h : butheTailRows1e12.all (fun r => decide (r.mHi ≤ 94)) = true := by
    decide +kernel
  intro r hr
  have hr' := List.all_eq_true.mp h r hr
  exact of_decide_eq_true hr'

theorem butheLastX_tail1e12 : butheLastX butheTailRows1e12 = 5120000000000000000 := by
  decide +kernel

private theorem exists_butheTail1e12Row_of_chain (r : ButheRow) (rs : List ButheRow)
    (hchain : (r :: rs).IsChain ButheOverlap) (x : ℝ)
    (hxlo : (r.x : ℝ) ≤ x) (hxhi : x ≤ 2 * (butheLastX (r :: rs) : ℝ)) :
    ∃ s ∈ r :: rs, (s.x : ℝ) ≤ x ∧ x ≤ 2 * (s.x : ℝ) := by
  induction rs generalizing r with
  | nil =>
      exact ⟨r, by simp, hxlo, by simpa [butheLastX] using hxhi⟩
  | cons s rs ih =>
      by_cases hxr : x ≤ 2 * (r.x : ℝ)
      · exact ⟨r, by simp, hxlo, hxr⟩
      · have hc := (List.isChain_cons (R := ButheOverlap) (x := r) (l := s :: rs)).mp hchain
        have hrs : s.x ≤ 2 * r.x := hc.1 s (by simp)
        have hrs' : (s.x : ℝ) ≤ 2 * (r.x : ℝ) := by exact_mod_cast hrs
        have hxr' : 2 * (r.x : ℝ) < x := lt_of_not_ge hxr
        have hxs : (s.x : ℝ) ≤ x := by linarith
        obtain ⟨u, hu, hulo, huhi⟩ := ih s hc.2 hxs (by simpa [butheLastX] using hxhi)
        exact ⟨u, List.mem_cons_of_mem r hu, hulo, huhi⟩

theorem butheTailRows1e12_covers {x : ℝ} (hxlo : (10 : ℝ) ^ (12 : ℕ) ≤ x)
    (hx19 : x ≤ (10 : ℝ) ^ (19 : ℕ)) :
    ∃ r ∈ butheTailRows1e12, (r.x : ℝ) ≤ x ∧ x ≤ 2 * (r.x : ℝ) := by
  apply exists_butheTail1e12Row_of_chain _ _ butheTailRows1e12_chain x
  · norm_num [butheTailRows1e12] at hxlo ⊢
    exact hxlo
  · change x ≤ 2 * (butheLastX butheTailRows1e12 : ℝ)
    rw [butheLastX_tail1e12]
    exact hx19.trans (by norm_num)

/-- Only twenty-four table rows remain once the range through `10^12` is
verified. -/
theorem task_lower_of_butheTail1e12
    (hLow : ∀ x : ℝ, (10 : ℝ) ^ (10 : ℕ) ≤ x →
      x ≤ (10 : ℝ) ^ (12 : ℕ) →
      -(0.94 * Real.sqrt x) ≤ Chebyshev.psi x - x)
    (hUpper : ∀ r ∈ butheTailRows1e12,
      ∀ t ∈ Set.Icc (r.x : ℝ) (2 * (r.x : ℝ)),
        (t - Chebyshev.psi t) / Real.sqrt t ≤ (r.mHi : ℝ) / 100)
    {x : ℝ} (hx10 : (10 : ℝ) ^ (10 : ℕ) ≤ x)
    (hx19 : x ≤ (10 : ℝ) ^ (19 : ℕ)) :
    -(0.94 * Real.sqrt x) ≤ Chebyshev.psi x - x := by
  by_cases hxlow : x ≤ (10 : ℝ) ^ (12 : ℕ)
  · exact hLow x hx10 hxlow
  · obtain ⟨r, hr, hrlo, hrhi⟩ := butheTailRows1e12_covers (le_of_not_ge hxlow) hx19
    have hxpos : 0 < x := by
      have h10 : (0 : ℝ) < (10 : ℝ) ^ 10 := by positivity
      exact h10.trans_le hx10
    have hsqrt : 0 < Real.sqrt x := Real.sqrt_pos.mpr hxpos
    have hrow := hUpper r hr x ⟨hrlo, hrhi⟩
    have hhi : (r.mHi : ℝ) / 100 ≤ (94 : ℝ) / 100 := by
      exact div_le_div_of_nonneg_right (by exact_mod_cast butheTailRows1e12_mHi_le_94 r hr) (by norm_num)
    have hle : (x - Chebyshev.psi x) / Real.sqrt x ≤ (94 : ℝ) / 100 :=
      hrow.trans hhi
    have hmul := (div_le_iff₀ hsqrt).mp hle
    linarith

end PsiLowerReduction
