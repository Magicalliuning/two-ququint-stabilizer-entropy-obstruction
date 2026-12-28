import Cayley

/-! The four minor formulas apply when neither a nor b is one. Prove the
pivot at frequencies 1 and 2 is nonzero for every active spectrum, including
both exceptional cases with just one parameter equal to one. -/

noncomputable section
open ComplexConjugate
namespace Q5

namespace Spec

def x (D : Spec) := cay D.a
def y (D : Spec) := cay D.b
def k (D : Spec) := scale D.a D.b
def Ordinary (D : Spec) : Prop := D.a ≠ 1 ∧ D.b ≠ 1
variable {D : Spec}
lemma Ordinary.ix (h : D.Ordinary) : Imag D.x := cay_im D.pa h.1
lemma Ordinary.iy (h : D.Ordinary) : Imag D.y := cay_im D.pb h.2
lemma Ordinary.nk (h : D.Ordinary) : D.k ≠ 0 := scale_ne D.pa D.pb h.1 h.2
lemma Ordinary.g11 (h : D.Ordinary) : D.gap 1 (-1) = D.k * (2*(D.x+D.y)) := by
  rw [D.gap11]
  unfold k scale x y cay
  field_simp [D.pa.nz,D.pb.nz,sub_ne_zero.mpr h.1,sub_ne_zero.mpr h.2]
  ring
lemma Ordinary.g22 (h : D.Ordinary) : D.gap 2 (-2) = D.k * (2*(D.x-D.y)) := by
  rw [D.gap22]
  unfold k scale x y cay
  field_simp [D.pa.nz,D.pb.nz,sub_ne_zero.mpr h.1,sub_ne_zero.mpr h.2]
  ring
lemma Ordinary.g12 (h : D.Ordinary) : D.gap 1 2 = D.k * (D.u*T D.x D.y) := by
  rw [D.gap12]
  unfold k scale T quad x y cay
  field_simp [D.pa.nz,D.pb.nz,sub_ne_zero.mpr h.1,sub_ne_zero.mpr h.2]
  ring
lemma Ordinary.g1m (h : D.Ordinary) : D.gap 1 (-2) = D.k * (conj D.v * U D.x D.y) := by
  rw [D.gap1m,D.pv.cj]
  unfold k scale U quad x y cay
  field_simp [D.pa.nz,D.pb.nz,sub_ne_zero.mpr h.1,sub_ne_zero.mpr h.2,D.pv.nz]
  ring

lemma Singular.mone (hs : D.Singular) (h : D.Ordinary) : D.a = -1 ∧ D.b = -1 := by
  obtain ⟨g1,g2⟩ := hs
  rw [h.g11] at g1
  rw [h.g22] at g2
  have e := (mul_eq_zero.mp g1).resolve_left h.nk
  have f := (mul_eq_zero.mp g2).resolve_left h.nk
  rw [← cay_zero h.1,← cay_zero h.2]
  change D.x = 0 ∧ D.y = 0
  exact ⟨by linear_combination (e+f)/4,by linear_combination (e-f)/4⟩

lemma ordinary_of_regular (h : ¬D.Singular) : D.Ordinary := by
  constructor
  · intro ha
    apply h
    rw [Singular,D.gap11,D.gap22,ha]
    simp
  · intro hb
    apply h
    rw [Singular,D.gap11,D.gap22,hb]
    simp
    ring

lemma gap_ne (h : D.Active) : D.gap 1 2 ≠ 0 := by
  by_cases ha : D.a = 1
  · have hb : D.b ≠ 1 := fun he => h ⟨ha,he⟩
    rw [D.gap12,ha]
    have hi : D.b⁻¹ ≠ 1 := by simpa using hb
    simp only [sub_self, mul_zero, zero_sub, div_one]
    exact mul_ne_zero D.pu.nz (neg_ne_zero.mpr (mul_ne_zero (sub_ne_zero.mpr hb)
      (sub_ne_zero.mpr hi)))
  by_cases hb : D.b = 1
  · rw [D.gap12,hb,inv_one,sub_self,mul_zero,sub_zero]
    exact mul_ne_zero (div_ne_zero D.pu.nz D.pa.nz)
      (mul_ne_zero (sub_ne_zero.mpr ha) (sub_ne_zero.mpr (Ne.symm ha)))
  have ho : D.Ordinary := ⟨ha,hb⟩
  rw [ho.g12]
  exact mul_ne_zero ho.nk (mul_ne_zero D.pu.nz (T_ne ho.ix ho.iy))

variable {P Q : Col} {E : Spec}
lemma Fits.spans (h : D.Fits P Q) (hn : D.Active) (h' : E.Fits P Q) :
    E.Fits D.L D.R := IsPair.transfer h h' (gap_ne hn)

lemma Fits.scale (h : E.Fits D.L D.R) : ∃ c : ℂ, ∀ i j, E.gap i j = c*D.gap i j :=
  IsPair.scale h
lemma Fits.singular (h : E.Fits D.L D.R) (hd : D.Singular) : E.Singular := by
  obtain ⟨c,he⟩ := h.scale
  simp only [Singular,he,hd.1,hd.2,mul_zero,and_self]

end Spec

end Q5
