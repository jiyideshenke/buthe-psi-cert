import ButheCert.ButheTable1

namespace PsiLowerReduction

/-- The remaining Büthe rows once `0.94` is verified through `5*10^11`. -/
def butheTailRows5e11 : List ButheRow :=
  { x := 500000000000, mLo := -67, mHi := 93 } :: butheRowsTail.drop 5

theorem butheTailRows5e11_chain : butheTailRows5e11.IsChain ButheOverlap := by
  decide +kernel

theorem butheTailRows5e11_card : butheTailRows5e11.length = 26 := by
  decide +kernel

theorem butheTailRows5e11_mHi_le_94 : ∀ r ∈ butheTailRows5e11, r.mHi ≤ 94 := by
  have h : butheTailRows5e11.all (fun r => decide (r.mHi ≤ 94)) = true := by
    decide +kernel
  intro r hr
  have hr' := List.all_eq_true.mp h r hr
  exact of_decide_eq_true hr'

theorem butheLastX_tail5e11 : butheLastX butheTailRows5e11 = 5120000000000000000 := by
  decide +kernel

private theorem exists_butheTail5e11Row_of_chain (r : ButheRow) (rs : List ButheRow)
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

theorem butheTailRows5e11_covers {x : ℝ} (hxlo : (5 : ℝ) * (10 : ℝ) ^ (11 : ℕ) ≤ x)
    (hx19 : x ≤ (10 : ℝ) ^ (19 : ℕ)) :
    ∃ r ∈ butheTailRows5e11, (r.x : ℝ) ≤ x ∧ x ≤ 2 * (r.x : ℝ) := by
  apply exists_butheTail5e11Row_of_chain _ _ butheTailRows5e11_chain x
  · norm_num [butheTailRows5e11] at hxlo ⊢
    exact hxlo
  · change x ≤ 2 * (butheLastX butheTailRows5e11 : ℝ)
    rw [butheLastX_tail5e11]
    exact hx19.trans (by norm_num)

/-- Only twenty-six table rows remain once the range through `5*10^11` is
verified. -/
theorem task_lower_of_butheTail5e11
    (hLow : ∀ x : ℝ, (10 : ℝ) ^ (10 : ℕ) ≤ x →
      x ≤ (5 : ℝ) * (10 : ℝ) ^ (11 : ℕ) →
      -(0.94 * Real.sqrt x) ≤ Chebyshev.psi x - x)
    (hUpper : ∀ r ∈ butheTailRows5e11,
      ∀ t ∈ Set.Icc (r.x : ℝ) (2 * (r.x : ℝ)),
        (t - Chebyshev.psi t) / Real.sqrt t ≤ (r.mHi : ℝ) / 100)
    {x : ℝ} (hx10 : (10 : ℝ) ^ (10 : ℕ) ≤ x)
    (hx19 : x ≤ (10 : ℝ) ^ (19 : ℕ)) :
    -(0.94 * Real.sqrt x) ≤ Chebyshev.psi x - x := by
  by_cases hxlow : x ≤ (5 : ℝ) * (10 : ℝ) ^ (11 : ℕ)
  · exact hLow x hx10 hxlow
  · obtain ⟨r, hr, hrlo, hrhi⟩ := butheTailRows5e11_covers (le_of_not_ge hxlow) hx19
    have hxpos : 0 < x := by
      have h10 : (0 : ℝ) < (10 : ℝ) ^ 10 := by positivity
      exact h10.trans_le hx10
    have hsqrt : 0 < Real.sqrt x := Real.sqrt_pos.mpr hxpos
    have hrow := hUpper r hr x ⟨hrlo, hrhi⟩
    have hhi : (r.mHi : ℝ) / 100 ≤ (94 : ℝ) / 100 := by
      exact div_le_div_of_nonneg_right (by exact_mod_cast butheTailRows5e11_mHi_le_94 r hr) (by norm_num)
    have hle : (x - Chebyshev.psi x) / Real.sqrt x ≤ (94 : ℝ) / 100 :=
      hrow.trans hhi
    have hmul := (div_le_iff₀ hsqrt).mp hle
    linarith

end PsiLowerReduction
