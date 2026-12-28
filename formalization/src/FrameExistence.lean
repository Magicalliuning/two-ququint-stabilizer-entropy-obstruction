import Weyl

noncomputable section
open ComplexConjugate
namespace Q5

/-! A direct construction avoids any assumption on the supplied direction.
Two symplectic transvections suffice. -/

lemma symp_add_left (x y z : V) : symp (x+y) z = symp x z + symp y z := by
  simp only [symp,dot,Prod.fst_add,Prod.snd_add]
  ring
lemma symp_add_right (x y z : V) : symp x (y+z) = symp x y + symp x z := by
  simp only [symp,dot,Prod.fst_add,Prod.snd_add]
  ring
lemma symp_smul_left (s : F) (x y : V) : symp (s • x) y = s*symp x y := by
  simpa using symp_smul x y s 1

def shear (v : V) (t : F) (x : V) := x + (t*symp v x) • v

lemma shear_inv (v x : V) (t : F) : shear v (-t) (shear v t x) = x := by
  unfold shear
  rw [symp_add_right,symp_smul_right,symp_self,mul_zero,add_zero,neg_mul,neg_smul,
    add_neg_cancel_right]

def move (v : V) (t : F) : V ≃ₗ[F] V where
  toFun := shear v t
  invFun := shear v (-t)
  left_inv x := shear_inv v x t
  right_inv x := by simpa only [neg_neg] using shear_inv v x (-t)
  map_add' x y := by
    simp only [shear,symp_add_right,mul_add,add_smul]
    abel
  map_smul' s x := by
    simp only [shear,symp_smul_right,RingHom.id_apply,smul_add,smul_smul]
    rw [mul_left_comm t s]

lemma move_form (v : V) (t : F) (x y : V) :
    symp (move v t x) (move v t y) = symp x y := by
  change symp (shear v t x) (shear v t y) = _
  unfold shear
  rw [symp_add_left,symp_add_right,symp_add_right,symp_smul_right,symp_smul_left,
    symp_smul,symp_self,symp_swap x v]
  ring

lemma move_to (x y : V) (h : symp x y ≠ 0) :
    ∃ e : V ≃ₗ[F] V, (∀ b c, symp (e b) (e c) = symp b c) ∧ e x=y := by
  let v := y-x
  have hv : symp v x ≠ 0 := by
    have h1 : symp v x = -symp x y := by
      rw [symp_swap v x]
      congr 1
      have h2 := symp_add_right x v x
      rw [show v+x = y from sub_add_cancel y x,symp_self,add_zero] at h2
      exact h2.symm
    exact h1 ▸ neg_ne_zero.mpr h
  refine ⟨move v (symp v x)⁻¹,move_form v _,?_⟩
  change x + ((symp v x)⁻¹ * symp v x) • v = _
  rw [inv_mul_cancel₀ hv,one_smul]
  exact add_sub_cancel _ _

lemma symp_witness {l : V} (hl : l ≠ 0) : ∃ w, symp w l ≠ 0 := by
  by_contra! h
  apply hl
  apply Prod.ext <;> apply Prod.ext
  · simpa [symp,dot] using h ((0,0),(1,0))
  · simpa [symp,dot] using h ((0,0),(0,1))
  · simpa [symp,dot] using h ((1,0),(0,0))
  · simpa [symp,dot] using h ((0,1),(0,0))

theorem frame_exists (l : V) (hl : l ≠ 0) : Nonempty (Frame l) := by
  have h : ∃ w, symp vertical w ≠ 0 ∧ symp w l ≠ 0 := by
    let v : V := ((0,1),(0,0))
    have hv : symp vertical v ≠ 0 := by rw [symp_axis];exact one_ne_zero
    by_cases h1 : symp v l = 0
    · obtain ⟨u,hu⟩ := symp_witness hl
      by_cases h2 : symp vertical u = 0
      · exact ⟨v+u,by rw [symp_add_right,h2,add_zero]; exact hv,
          by rw [symp_add_left,h1,zero_add];exact hu⟩
      · exact ⟨u,h2,hu⟩
    · exact ⟨v,hv,h1⟩
  obtain ⟨w,hw,hw'⟩ := h
  obtain ⟨e,f,he⟩ := move_to _ _ hw
  obtain ⟨e',f',he'⟩ := move_to _ _ hw'
  exact ⟨e.trans e',fun b c => (f' (e b) (e c)).trans (f b c),
    (congrArg e' he).trans he'⟩

end Q5
