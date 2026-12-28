import Weyl

/-! First sum over all 625 displacements. On a projected row, nonzero vertical
translations give orthogonal states. The five vertical modulations through
any transverse label contribute equal squared moduli. -/

noncomputable section
open ComplexConjugate
namespace Q5

lemma sum_X (a : X) : (∑ v, χ (dot v a)) = if a = 0 then 25 else 0 := by
  rw [Fintype.sum_prod_type]
  simp only [dot, chi_add, ← Finset.mul_sum, ← Finset.sum_mul]
  simp_rw [mul_comm _ a.1, mul_comm _ a.2, sum_chi]
  rw [Prod.mk.eta (p := a) |>.symm]
  simp only [Prod.mk_eq_zero]
  by_cases hx : a.1 = 0 <;> by_cases hy : a.2 = 0 <;> norm_num [hx,hy]

lemma sum_X_pair (x y c : X) :
    (∑ v, conj (χ (dot v (x-c))) * χ (dot v (y-c))) =
      if x = y then 25 else 0 := by
  have h (v : X) : -dot v (x-c) + dot v (y-c) = dot v (y-x) := by
    simp only [dot, Prod.fst_sub, Prod.snd_sub]
    ring
  simp_rw [conj_chi, ← chi_add, h]
  simp only [sum_X, sub_eq_zero, eq_comm (a := y) (b := x)]

lemma energy_X (g : State) (c : X) :
    ∑ v, sq (∑ x, χ (dot v (x-c)) * g x) = 25 * ∑ x, sq (g x) := by
  simp only [sq, map_sum, map_mul, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro x _
  rw [Finset.sum_comm]
  simp_rw [show ∀ a b c d : ℂ, a * b * (c * d) = (a*c)*(b*d) by intros; ring,
    ← Finset.sum_mul, sum_X_pair]
  simp

lemma energy_shift (w : State) (u : X) :
    ∑ v, sq (ip w (W (u,v) w)) =
      25 * ∑ x, sq (w x) * sq (w (x-u)) := by
  let g := fun x => conj (w x) * w (x-u)
  have he (v : X) : ip w (W (u,v) w) =
      ∑ x, χ (dot v (x - (2:F)⁻¹ • u)) * g x := by
    unfold ip
    apply Finset.sum_congr rfl
    intro x _
    dsimp [W,g]
    ring
  simp_rw [he]
  rw [energy_X]
  congr 1
  exact Finset.sum_congr rfl (fun x _ => by
    dsimp [g]
    rw [sq_mul, show sq (conj (w x)) = sq (w x) by
      unfold sq
      rw [starRingEnd_self_apply, mul_comm]])

lemma energy_W (w : State) : ∑ b, sq (ip w (W b w)) = 25 * ip w w ^ 2 := by
  rw [Fintype.sum_prod_type]
  simp_rw [energy_shift]
  rw [← Finset.mul_sum, Finset.sum_comm]
  have h (x : X) : ∑ u, sq (w (x-u)) = ip w w :=
    Equiv.sum_comp (Equiv.subLeft x) (fun y => sq (w y))
  simp_rw [← Finset.mul_sum, h, ← Finset.sum_mul]
  rw [pow_two]
  rfl

variable {l : V}

lemma shifted_vanish (S : Frame l) (z : State) (j : F) (b : V) (h : b.1.2 ≠ 0) :
    ip (row l z j) (W (S.e b) (row l z j)) = 0 := by
  apply eigen_orth (eigen_row l z j) (eigen_W (eigen_row l z j) _)
  have hs := S.form vertical b
  rw [S.axis, symp_axis] at hs
  rw [hs]
  exact fun he => h (add_right_cancel (he.symm.trans (zero_add _).symm))

lemma shifted_sq (S : Frame l) (z : State) (j : F) (a : X) (s t : F) :
    sq (ip (row l z j) (W (S.e ((a.1,s),(a.2,t))) (row l z j))) =
      if s = 0 then sq (A S z a j) else 0 := by
  split_ifs with hs
  · subst s
    rw [S.joint_eq, ← W_ortho _ _ (S.cross_orth a t), row_eigen]
    have hs : ip (row l z j) (W (S.e (transverse a)) (fun x => χ (j*t)*row l z j x)) =
        χ (j*t) * A S z a j := by
      unfold A ip
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun x _ => by rw [W_scalar, mul_left_comm]
    rw [hs, sq_mul, show sq (χ (j*t)) = 1 from chi_unit _, one_mul]
  · rw [shifted_vanish S z j _ hs]
    simp [sq]

lemma row_energy (S : Frame l) (z : State) (j : F) :
    ∑ a, sq (A S z a j) = 5 * A S z 0 j ^ 2 := by
  let f := fun b => sq (ip (row l z j) (W b (row l z j)))
  let e := (Equiv.prodProdProdComm F F F F).trans S.e.toEquiv
  have hv : ∑ b, f (e b) = 25 * A S z 0 j ^ 2 := by
    rw [Equiv.sum_comp, A_zero, ← energy_W]
  rw [Fintype.sum_prod_type] at hv
  have hh (a : X) : ∑ b : X, f (e (a,b)) = 5 * sq (A S z a j) := by
    rw [Fintype.sum_prod_type]
    change (∑ s : F, ∑ t : F, sq (ip (row l z j)
      (W (S.e ((a.1,s),(a.2,t))) (row l z j)))) = _
    simp_rw [shifted_sq]
    simp [F, ZMod.card]
  simp_rw [hh, ← Finset.mul_sum] at hv
  linear_combination hv / 5

lemma row_parseval (S : Frame l) (z : State) (j : F) :
    ∑ a : Label, sq (A S z a j) = 4 * A S z 0 j ^ 2 := by
  have h := row_energy S z j
  rw [Fintype.sum_eq_add_sum_subtype_ne _ (0 : X)] at h
  have hc : sq (A S z 0 j) = A S z 0 j ^ 2 := by
    rw [A_zero, sq, ip_conj, pow_two]
  rw [hc] at h
  linear_combination h

end Q5
