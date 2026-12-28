import Fourier

/-! The displacement law fixes the sign and half-phase conventions. Summing the
spectral projections gives the original state. Joint readings are evaluated
before any reindexing, with the transverse label allowed to be zero. -/

noncomputable section
open ComplexConjugate
namespace Q5

lemma two_ne : (2 : F) ≠ 0 := by decide
lemma dot_symm (x y : X) : dot x y = dot y x := by unfold dot; ring
lemma symp_self (b : V) : symp b b = 0 := by simp [symp, dot_symm b.2 b.1]
lemma symp_swap (b c : V) : symp b c = -symp c b := by unfold symp dot; ring
lemma symp_smul (b c : V) (s t : F) : symp (s • b) (t • c) = s*t*symp b c := by
  simp only [symp, dot, Prod.smul_fst, Prod.smul_snd, smul_eq_mul]
  ring
lemma symp_smul_right (b c : V) (t : F) : symp b (t • c) = t*symp b c := by
  simpa using symp_smul b c 1 t
lemma symp_axis (b : V) : symp vertical b = b.1.2 := by simp [vertical, symp, dot]

lemma W_zero (z : State) : W 0 z = z := by
  ext y : 1
  simp [W, dot, chi_zero]

lemma W_comp (b c : V) (z : State) (x : X) :
    W b (W c z) x = χ (symp b c / 2) * W (b+c) z x := by
  simp only [W, Prod.fst_add, Prod.snd_add, sub_sub, ← mul_assoc, ← chi_add]
  congr 2
  simp only [dot, symp, Prod.fst_sub, Prod.snd_sub, Prod.fst_add, Prod.snd_add,
    Prod.smul_fst, Prod.smul_snd, smul_eq_mul]
  field_simp [two_ne]
  ring

lemma W_ortho (b c : V) (h : symp b c = 0) (z : State) :
    W b (W c z) = W (b+c) z := by
  funext x
  rw [W_comp, h, zero_div, chi_zero, one_mul]

lemma W_axis (l : V) (t r : F) (z : State) :
    W (t • l) (W (r • l) z) = W ((t+r) • l) z := by
  rw [W_ortho _ _ (by rw [symp_smul, symp_self, mul_zero]), add_smul]

lemma W_adjoint (b : V) (z w : State) : ip (W b z) w = ip z (W (-b) w) := by
  unfold ip
  rw [← Equiv.sum_comp (Equiv.addRight b.1) (fun x => conj (W b z x) * w x)]
  apply Finset.sum_congr rfl
  intro x _
  simp only [Equiv.coe_addRight, W, add_sub_cancel_right, map_mul, conj_chi, Prod.fst_neg,
    Prod.snd_neg, sub_neg_eq_add, ← mul_assoc]
  rw [mul_comm _ (conj (z x))]
  congr 3
  simp only [dot, Prod.fst_sub, Prod.snd_sub, Prod.fst_add, Prod.snd_add, Prod.fst_neg,
    Prod.snd_neg, Prod.smul_fst, Prod.smul_snd, smul_eq_mul]
  field_simp [two_ne]
  ring

lemma ip_W (b : V) (z w : State) : ip (W b z) (W b w) = ip z w := by
  rw [W_adjoint, W_ortho _ _ (by simpa [symp_self] using symp_smul b b (-1) 1), neg_add_cancel, W_zero]

lemma ip_conj (z w : State) : conj (ip z w) = ip w z := by
  simp only [ip, map_sum, map_mul, starRingEnd_self_apply]
  exact Finset.sum_congr rfl (fun _ _ => mul_comm ..)

lemma ip_scalar (z w : State) (a b : ℂ) :
    ip (fun x => a*z x) (fun x => b*w x) = conj a * b * ip z w := by
  unfold ip
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro x _
  rw [map_mul]
  ring

lemma ip_self_nonneg (z : State) : ∃ p : ℝ, 0 ≤ p ∧ ip z z = p := by
  refine ⟨∑ x, Complex.normSq (z x), Finset.sum_nonneg (fun x _ => Complex.normSq_nonneg _), ?_⟩
  simp only [ip, Complex.ofReal_sum, Complex.normSq_eq_conj_mul_self]

lemma W_scalar (b : V) (a : ℂ) (z : State) (x : X) :
    W b (fun y => a * z y) x = a * W b z x := by unfold W; ring

lemma W_swap (b c : V) (z : State) (x : X) :
    W b (W c z) x = χ (symp b c) * W c (W b z) x := by
  rw [W_comp, W_comp, symp_swap c b, add_comm c b, ← mul_assoc, ← chi_add]
  congr 2
  field_simp [two_ne]
  ring

lemma row_eigen (l : V) (z : State) (j t : F) :
    W (t • l) (row l z j) = fun x => χ (j*t) * row l z j x := by
  funext x
  change χ _ * ((∑ r, χ (-(j*r)) * W (r • l) z (x - (t • l).1)) / 5) =
    χ (j*t) * ((∑ r, χ (-(j*r)) * W (r • l) z x) / 5)
  rw [← Equiv.sum_comp (Equiv.addLeft t) (fun r => χ (-(j*r)) * W (r • l) z x),
    ← mul_div_assoc, ← mul_div_assoc, Finset.mul_sum, Finset.mul_sum]
  congr 1
  apply Finset.sum_congr rfl
  intro r _
  rw [Equiv.coe_addLeft, mul_left_comm, ← mul_assoc (χ (j*t)), ← chi_add,
    show j*t + -(j*(t+r)) = -(j*r) by ring, ← W_axis]
  rfl

lemma row_sum (l : V) (z : State) (x : X) : ∑ j, row l z j x = z x := by
  unfold row
  simp only [div_eq_mul_inv, ← Finset.sum_mul]
  rw [Finset.sum_comm]
  simp_rw [← Finset.sum_mul, show ∀ j t : F, -(j*t) = (-t)*j by intros; ring, sum_chi]
  simp [W_zero]
  ring

def Eigen (l : V) (j : F) (w : State) : Prop :=
  W l w = fun x => χ j * w x

lemma eigen_row (l : V) (z : State) (j : F) : Eigen l j (row l z j) := by
  simpa [Eigen] using row_eigen l z j 1

lemma eigen_W {l : V} {j : F} {w : State} (h : Eigen l j w) (b : V) :
    Eigen l (symp l b + j) (W b w) := by
  unfold Eigen at *
  funext x
  rw [W_swap, h, W_scalar, ← mul_assoc, ← chi_add]

lemma eigen_orth {l : V} {i j : F} {w v : State}
    (hw : Eigen l i w) (hv : Eigen l j v) (hne : i ≠ j) : ip w v = 0 := by
  have H := ip_W l w v
  unfold Eigen at hw hv
  rw [hw, hv, ip_scalar, conj_chi, ← chi_add] at H
  have hn : χ (-i+j) ≠ 1 := by
    rw [Ne, chi_eq_one, neg_add_eq_zero]
    exact hne
  exact (mul_eq_zero.mp (show (χ (-i+j)-1) * ip w v = 0 by
    rw [sub_mul, H, one_mul, sub_self])).resolve_left (sub_ne_zero.mpr hn)

lemma row_inner {l : V} {j : F} {w : State} (z : State) (hw : Eigen l j w) :
    ip z w = ip (row l z j) w := by
  calc
    _ = ∑ i, ip (row l z i) w := by
      unfold ip
      rw [Finset.sum_comm (s := (Finset.univ : Finset F))]
      simp_rw [← Finset.sum_mul, ← map_sum, row_sum]
    _ = _ := Finset.sum_eq_single_of_mem _ (Finset.mem_univ j)
      (fun i _ hi => eigen_orth (eigen_row l z i) hw hi)

variable {l : V}

lemma Frame.trans_orth (S : Frame l) (a : X) : symp l (S.e (transverse a)) = 0 := by
  have h := S.form vertical (transverse a)
  rw [S.axis, symp_axis] at h
  exact h

lemma Frame.cross_orth (S : Frame l) (a : X) (t : F) :
    symp (S.e (transverse a)) (t • l) = 0 := by
  rw [symp_smul_right, symp_swap, S.trans_orth, neg_zero, mul_zero]

lemma Frame.joint_eq (S : Frame l) (a : X) (t : F) :
    S.e ((a.1,0),(a.2,t)) = S.e (transverse a) + t • l := by
  have h : ((a.1,0),(a.2,t)) = transverse a + t • vertical := by
    simp [transverse, vertical, Prod.smul_mk, Prod.mk_add_mk]
  rw [h, map_add, map_smul, S.axis]

lemma Frame.joint_ne (S : Frame l) {a : X} (ha : a ≠ 0) (t : F) :
    S.e (transverse a) + t • l ≠ 0 := by
  rw [← S.joint_eq]
  intro h
  have h0 : ((a.1,0),(a.2,t)) = (0:V) := S.e.injective (h.trans (map_zero S.e).symm)
  exact ha (Prod.ext (congrArg (fun b : V => b.1.1) h0) (congrArg (fun b : V => b.2.1) h0))

lemma A_neg (S : Frame l) (z : State) (a : X) (j : F) :
    A S z (-a) j = conj (A S z a j) := by
  unfold A
  rw [ip_conj, W_adjoint, ← map_neg]
  simp [transverse]

lemma A_zero (S : Frame l) (z : State) (j : F) :
    A S z 0 j = ip (row l z j) (row l z j) := by
  unfold A
  rw [show transverse 0 = 0 by rfl, map_zero, W_zero]

lemma joint_row (S : Frame l) (z : State) (a : X) (t j : F) :
    ip z (W (S.e (transverse a) + t • l) (row l z j)) = χ (j*t) * A S z a j := by
  rw [← W_ortho _ _ (S.cross_orth a t), row_eigen]
  have he := eigen_W (eigen_row l z j) (S.e (transverse a))
  rw [S.trans_orth, zero_add] at he
  rw [A, ← row_inner z he]
  unfold ip
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro x _
  rw [W_scalar, mul_left_comm]

lemma joint_reading (S : Frame l) (z : State) (a : X) (t : F) :
    ip z (W (S.e (transverse a) + t • l) z) = ∑ j, χ (j*t) * A S z a j := by
  simp_rw [← joint_row]
  unfold ip W
  rw [Finset.sum_comm (s := (Finset.univ : Finset F))]
  simp_rw [← Finset.mul_sum, row_sum]

lemma unit_rows (S : Frame l) {z : State} (hz : UnitState z) :
    (∑ j, A S z 0 j) = 1 := by
  simpa [chi_zero, W_zero, show transverse 0 = 0 by rfl, show ip z z = 1 from hz] using
    (joint_reading S z 0 0).symm

lemma vertical_reading (S : Frame l) {z : State} (hz : Flat z) (hl : l ≠ 0) :
    sq (∑ j, χ j * A S z 0 j) = 1 / 26 := by
  have h := joint_reading S z 0 1
  simp only [show transverse 0 = 0 by rfl, map_zero, zero_add, one_smul, mul_one] at h
  rw [← h, sq_normSq, hz _ hl]
  norm_num

lemma transverse_reading (S : Frame l) {z : State} (hz : Flat z) (a : Label) (t : F) :
    sq (∑ j, χ (j*t) * A S z a j) = 1 / 26 := by
  rw [← joint_reading, sq_normSq, hz _ (S.joint_ne a.property t)]
  norm_num

end Q5
