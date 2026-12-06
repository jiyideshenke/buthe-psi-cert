import Mathlib
import Mathlib.Data.List.Chain

open scoped BigOperators

namespace PsiLowerReduction

structure ButheRow where
  x : ℕ
  mLo : ℤ
  mHi : ℤ

def butheRow0 : ButheRow :=
  { x := 10000000000, mLo := -77, mHi := 85 }

def butheRowsTail : List ButheRow := [
  { x := 20000000000, mLo := -75, mHi := 64 },
  { x := 40000000000, mLo := -73, mHi := 80 },
  { x := 80000000000, mLo := -80, mHi := 86 },
  { x := 160000000000, mLo := -88, mHi := 68 },
  { x := 320000000000, mLo := -88, mHi := 78 },
  { x := 640000000000, mLo := -66, mHi := 74 },
  { x := 1000000000000, mLo := -80, mHi := 81 },
  { x := 2000000000000, mLo := -79, mHi := 76 },
  { x := 4000000000000, mLo := -73, mHi := 73 },
  { x := 8000000000000, mLo := -80, mHi := 76 },
  { x := 16000000000000, mLo := -80, mHi := 68 },
  { x := 32000000000000, mLo := -67, mHi := 93 },
  { x := 64000000000000, mLo := -78, mHi := 77 },
  { x := 100000000000000, mLo := -79, mHi := 72 },
  { x := 200000000000000, mLo := -60, mHi := 76 },
  { x := 400000000000000, mLo := -65, mHi := 73 },
  { x := 800000000000000, mLo := -81, mHi := 88 },
  { x := 1600000000000000, mLo := -66, mHi := 86 },
  { x := 3200000000000000, mLo := -74, mHi := 86 },
  { x := 6400000000000000, mLo := -73, mHi := 66 },
  { x := 10000000000000000, mLo := -88, mHi := 74 },
  { x := 20000000000000000, mLo := -87, mHi := 70 },
  { x := 40000000000000000, mLo := -65, mHi := 73 },
  { x := 80000000000000000, mLo := -82, mHi := 77 },
  { x := 160000000000000000, mLo := -71, mHi := 92 },
  { x := 320000000000000000, mLo := -78, mHi := 71 },
  { x := 640000000000000000, mLo := -94, mHi := 82 },
  { x := 1280000000000000000, mLo := -94, mHi := 75 },
  { x := 2560000000000000000, mLo := -82, mHi := 86 },
  { x := 5120000000000000000, mLo := -83, mHi := 94 }
]

def butheTable1 : List ButheRow := butheRow0 :: butheRowsTail

def butheRowOK (r : ButheRow) : Bool :=
  decide (-100 ≤ r.mLo ∧ r.mLo ≤ r.mHi ∧ r.mHi ≤ 100)

theorem butheTable1_rows_ok : butheTable1.all butheRowOK = true := by
  decide +kernel

theorem butheTable1_card : butheTable1.length = 31 := by
  decide +kernel

theorem butheTable1_mHi_le_94 : ∀ r ∈ butheTable1, r.mHi ≤ 94 := by
  have h : butheTable1.all (fun r => decide (r.mHi ≤ 94)) = true := by
    decide +kernel
  intro r hr
  have hr' := List.all_eq_true.mp h r hr
  exact of_decide_eq_true hr'

def butheLastX : List ButheRow → ℕ
  | [] => 0
  | [r] => r.x
  | _ :: rs => butheLastX rs

theorem butheLastX_table1 : butheLastX butheTable1 = 5120000000000000000 := by
  decide +kernel

def ButheOverlap (r s : ButheRow) : Prop := s.x ≤ 2 * r.x

instance (r s : ButheRow) : Decidable (ButheOverlap r s) :=
  inferInstanceAs (Decidable (s.x ≤ 2 * r.x))

theorem butheTable1_chain : butheTable1.IsChain ButheOverlap := by
  decide +kernel

private theorem exists_butheRow_of_chain (r : ButheRow) (rs : List ButheRow)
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

theorem butheTable1_covers {x : ℝ} (hx10 : (10 : ℝ) ^ 10 ≤ x)
    (hx19 : x ≤ (10 : ℝ) ^ 19) :
    ∃ r ∈ butheTable1, (r.x : ℝ) ≤ x ∧ x ≤ 2 * (r.x : ℝ) := by
  apply exists_butheRow_of_chain butheRow0 butheRowsTail butheTable1_chain x
  · norm_num [butheRow0] at hx10 ⊢
    exact hx10
  · change x ≤ 2 * (butheLastX butheTable1 : ℝ)
    rw [butheLastX_table1]
    exact hx19.trans (by norm_num)

/-- The 31 certified upper bounds from Büthe Table 1 imply the frozen lower
bound on the slightly larger interval covered by the table. -/
theorem task_lower_of_butheTable1
    (hUpper : ∀ r ∈ butheTable1, ∀ t ∈ Set.Icc (r.x : ℝ) (2 * (r.x : ℝ)),
      (t - Chebyshev.psi t) / Real.sqrt t ≤ (r.mHi : ℝ) / 100)
    {x : ℝ} (hx10 : (10 : ℝ) ^ 10 ≤ x) (hx19 : x ≤ (10 : ℝ) ^ 19) :
    -(0.94 * Real.sqrt x) ≤ Chebyshev.psi x - x := by
  obtain ⟨r, hr, hrlo, hrhi⟩ := butheTable1_covers hx10 hx19
  have hxpos : 0 < x := by
    have h10 : (0 : ℝ) < (10 : ℝ) ^ 10 := by positivity
    exact h10.trans_le hx10
  have hsqrt : 0 < Real.sqrt x := Real.sqrt_pos.mpr hxpos
  have hrow := hUpper r hr x ⟨hrlo, hrhi⟩
  have hhi : (r.mHi : ℝ) / 100 ≤ (94 : ℝ) / 100 := by
    exact div_le_div_of_nonneg_right (by exact_mod_cast butheTable1_mHi_le_94 r hr) (by norm_num)
  have hle : (x - Chebyshev.psi x) / Real.sqrt x ≤ (94 : ℝ) / 100 :=
    hrow.trans hhi
  have hmul := (div_le_iff₀ hsqrt).mp hle
  linarith

end PsiLowerReduction
