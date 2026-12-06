import ButheCert.ButheTheorem2
import ButheCert.ButheTable1
import ButheCert.ButheTail11
import ButheCert.ButheTail5e11
import ButheCert.ButheTail1e12
import ButheCert.ButheConstants

/-!
# Axiom footprint of the Büthe formalisation

The #print axioms commands below must list only the three standard Lean/Mathlib
axioms (propext, Classical.choice, Quot.sound) — in particular no sorryAx and no
extra trusted axiom.
-/

#print axioms ButheCert.buthe_goal
#print axioms ButheCert.buthe_transfer_upper
#print axioms ButheCert.buthe_transfer_lower
#print axioms ButheCert.buthe_theta_eq_sum_Icc
#print axioms PsiLowerReduction.butheTable1_rows_ok
#print axioms PsiLowerReduction.butheTable1_covers
#print axioms PsiLowerReduction.task_lower_of_butheTable1
#print axioms PsiLowerReduction.task_lower_of_butheTail1e12
#print axioms ButheCert.buthe_1_6
#print axioms ButheCert.transfer_upper_at
#print axioms ButheCert.coef_ineq
#print axioms ButheCert.u_four
#print axioms ButheCert.buthe_1_7
#print axioms ButheCert.transfer_lower_at
