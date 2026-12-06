import ButheCert.ButheTheorem2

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
