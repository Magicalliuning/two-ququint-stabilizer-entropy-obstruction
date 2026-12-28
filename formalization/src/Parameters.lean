import Reflection

/-! Compute two independent frequency rows and their conjugates before any
division by a-1 or b-1. Active excludes precisely the character case. -/

noncomputable section
open ComplexConjugate
namespace Q5

lemma Phase.pow {z : ℂ} (hz : Phase z) (n : ℕ) : Phase (z^n) := by
  unfold Phase at *
  rw [map_pow, ← mul_pow, hz,one_pow]

namespace Spec
def a (D : Spec) : ℂ := D.u^2 / D.v
def b (D : Spec) : ℂ := D.u * D.v^2
def gap (D : Spec) := minor D.L D.R
def Active (D : Spec) := ¬(D.a = 1 ∧ D.b = 1)
def Singular (D : Spec) := D.gap 1 (-1) = 0 ∧ D.gap 2 (-2) = 0
def Roots (D : Spec) := D.u^10 = 1 ∧ D.v^10 = 1

lemma pa (D : Spec) : Phase D.a := (D.pu.pow _).div D.pv
lemma pb (D : Spec) : Phase D.b := D.pu.mul (D.pv.pow _)

lemma L_neg (D : Spec) (t : F) : D.L (-t) = conj (D.L t) := by
  unfold L
  rw [show -t-1 = -(t+1) by ring,show -t+1 = -(t-1) by ring,D.neg,D.neg,D.neg,
    map_sub,map_mul,map_pow,mul_comm (conj (D.f (t+1)))]
lemma R_neg (D : Spec) (t : F) : D.R (-t) = conj (D.R t) := by
  unfold R
  rw [show -t-1 = -(t+1) by ring,show -t+1 = -(t-1) by ring,
    show -t-2 = -(t+2) by ring,show -t+2 = -(t-2) by ring,
    D.neg,D.neg,D.neg,D.neg,map_sub,map_mul,map_mul,mul_comm (conj (D.f (t+1))),
    mul_comm (conj (D.f (t+2)))]
lemma L1 (D : Spec) : D.L 1 = D.v * (D.a-1) := by
  unfold L
  rw [sub_self,D.zero,one_mul,show (1:F)+1=2 by decide]
  change D.u^2-D.v = _
  unfold a
  field_simp [D.pv.nz]
lemma R1 (D : Spec) : D.R 1 = D.v * (D.b⁻¹-1) := by
  unfold R
  rw [sub_self,D.zero,one_mul,show (1:F)+1=2 by decide,
    show (1:F)-2 = -1 by decide,show (1:F)+2 = -2 by decide,D.neg,D.neg]
  change conj D.u * conj D.v - D.v = _
  rw [D.pu.cj,D.pv.cj]
  unfold b
  field_simp [D.pv.nz,D.pu.nz]

lemma L2 (D : Spec) : D.L 2 = D.u⁻¹ * (D.b - D.a) := by
  unfold L
  rw [show (2:F)-1 = 1 by decide,show (2:F)+1 = -2 by decide,D.neg]
  change D.v^2 - D.u * conj D.v = _
  rw [D.pv.cj]
  unfold a b
  field_simp [D.pv.nz,D.pu.nz]

lemma R2 (D : Spec) : D.R 2 = D.u⁻¹ * (1-D.a) := by
  unfold R
  rw [sub_self,D.zero,one_mul,show (2:F)+2 = -1 by decide,
    show (2:F)-1 = 1 by decide,show (2:F)+1 = -2 by decide,D.neg,D.neg]
  change conj D.u - D.u * conj D.v = _
  rw [D.pu.cj,D.pv.cj]
  unfold a
  field_simp [D.pv.nz,D.pu.nz]


lemma a_one (D : Spec) (ha : D.a = 1) : D.v = D.u^2 :=
  (div_eq_one_iff_eq D.pv.nz |>.mp ha).symm
lemma b_one (D : Spec) (hb : D.b = 1) : D.u = (D.v^2)⁻¹ :=
  eq_inv_of_mul_eq_one_left hb
lemma a_minus (D : Spec) (ha : D.a = -1) : D.v = -D.u^2 := by
  have h := (div_eq_iff D.pv.nz).mp ha
  linear_combination h
lemma b_of_a1 (D : Spec) (ha : D.a = 1) : D.b = D.u^5 := by
  rw [b,D.a_one ha]
  ring
lemma b_of_am (D : Spec) (ha : D.a = -1) : D.b = D.u^5 := by
  rw [b,D.a_minus ha]
  ring
lemma a_of_b1 (D : Spec) (hb : D.b = 1) : D.a = (D.v^5)⁻¹ := by
  rw [a,D.b_one hb]
  field_simp [D.pv.nz]

lemma roots_of_inactive {D : Spec} (h : ¬ D.Active) : D.Roots := by
  obtain ⟨ha,hb⟩ := not_not.mp h
  rw [D.b_of_a1 ha] at hb
  have hu : D.u^10 = 1 := by rw [show 10=5*2 by decide,pow_mul,hb,one_pow]
  exact ⟨hu,by rw [D.a_one ha,← pow_mul,mul_comm,pow_mul,hu,one_pow]⟩

lemma gap11 (D : Spec) : D.gap 1 (-1) =
    (D.a-1)*(D.b-1) - (D.a⁻¹-1)*(D.b⁻¹-1) := by
  unfold gap minor
  rw [D.L_neg,D.R_neg,D.L1,D.R1]
  simp only [map_mul,map_sub,map_inv₀,map_one,D.pv.cj,D.pa.cj,D.pb.cj,inv_inv]
  field_simp [D.pv.nz]

lemma gap22 (D : Spec) : D.gap 2 (-2) =
    (D.b-D.a)*(1-D.a⁻¹) - (D.b⁻¹-D.a⁻¹)*(1-D.a) := by
  unfold gap minor
  rw [D.L_neg,D.R_neg,D.L2,D.R2]
  simp only [map_mul,map_sub,map_inv₀,map_one,D.pu.cj,D.pa.cj,D.pb.cj,inv_inv]
  field_simp [D.pu.nz]

lemma gap12 (D : Spec) : D.gap 1 2 = D.u / D.a *
    ((D.a-1)*(1-D.a) - (D.b-D.a)*(D.b⁻¹-1)) := by
  have hv : D.v * D.u⁻¹ = D.u / D.a := by
    rw [a]; field_simp [D.pu.nz,D.pv.nz]
  unfold gap minor
  rw [D.L1,D.L2,D.R1,D.R2,← hv]
  ring
lemma gap1m (D : Spec) : D.gap 1 (-2) = D.b / D.v *
    ((D.a-1)*(1-D.a⁻¹) - (D.b⁻¹-D.a⁻¹)*(D.b⁻¹-1)) := by
  have hv : D.v * D.u = D.b / D.v := by
    rw [b]; field_simp [D.pv.nz]

  unfold gap minor
  rw [D.L_neg,D.R_neg,D.L1,D.L2,D.R1,D.R2,← hv]
  simp only [map_mul,map_sub,map_inv₀,map_one,D.pu.cj,D.pa.cj,D.pb.cj,inv_inv]
  ring

end Spec

end Q5
