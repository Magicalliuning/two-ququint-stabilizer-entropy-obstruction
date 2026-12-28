import Dilation

/-! Scale -1 would reflect a time sequence about some row and negate
every oriented two-row minor in frequency coordinates. -/

noncomputable section
open ComplexConjugate
namespace Q5

namespace Spec
variable {D E : Spec}

lemma Match.flip (m : D.Match E (-1)) : E.a = D.a⁻¹ ∧ E.b = D.b⁻¹ := by
  constructor
  · apply cay_inj m.oe.1 (by simpa using m.od.1)
    rw [cay_inv D.pa m.od.1]
    exact m.xs.trans (neg_one_mul _)
  · apply cay_inj m.oe.2 (by simpa using m.od.2)
    rw [cay_inv D.pb m.od.2]
    exact m.ys.trans (neg_one_mul _)

lemma Match.flip_det (m : D.Match E (-1)) (i j : F) : E.gap i j = -D.gap i j := by
  obtain ⟨ha,hb⟩ := m.flip
  have hk : E.k = D.k := by rw [k,k,ha,hb,scale_inv D.pa D.pb]
  have e := m.det i j
  rw [hk] at e
  apply mul_right_cancel₀ m.od.nk
  linear_combination e

lemma flip_factor (ha : E.a = D.a⁻¹) (hb : E.b = D.b⁻¹) :
    ∃ k : F, E.u = χ k * conj D.u ∧ E.v = χ k ^2 * conj D.v := by
  unfold a at ha
  unfold b at hb
  field_simp [D.pu.nz,D.pv.nz,E.pu.nz,E.pv.nz] at ha hb
  have hev : (E.u * D.u)^2 = E.v * D.v := by linear_combination ha
  have h5 : (E.u * D.u)^5 = 1 := by
    rw [show 5 = 1+2*2 by decide,pow_add,pow_one,pow_mul,hev]
    linear_combination hb
  obtain ⟨k,hk⟩ := fifth_root h5
  refine ⟨k,?_,?_⟩
  · rw [hk,D.pu.cj,mul_assoc,mul_inv_cancel₀ D.pu.nz,mul_one]
  · rw [hk,hev,D.pv.cj,mul_assoc,mul_inv_cancel₀ D.pv.nz,mul_one]

lemma flip_spectrum (m : D.Match E (-1)) : ∃ k, ∀ i, E.f i = χ (k*i)*D.f (-i) := by
  obtain ⟨k,hk,hk'⟩ := flip_factor m.flip.1 m.flip.2
  have h1 : E.f 1 = χ (k*1)*D.f (-1) := by rw [mul_one,D.neg]; exact hk
  have h2 : E.f 2 = χ (k*2)*D.f (-2) := by
    rw [show k*2=k+k by ring,chi_add,← pow_two,D.neg]
    exact hk'
  have hn (i : F) (h : E.f i = χ (k*i)*D.f (-i)) :
      E.f (-i) = χ (k*(-i))*D.f (- -i) := by
    rw [E.neg,h,map_mul,conj_chi,mul_neg,← D.neg]
  refine ⟨k,fun i => ?_⟩
  rcases cases5 i with rfl|rfl|rfl|rfl|rfl
  · simp [D.zero,E.zero,chi_zero]
  · exact h1
  · exact h2
  · exact hn 2 h2
  · exact hn 1 h1

/-- Five times the inverse transform. -/
def time (D : Spec) (s : F) := ∑ t, D.f t * χ (t*s)

lemma shifted_reflection (m : D.Match E (-1)) :
    ∃ r, ∀ i, E.time (r+i) = D.time (r-i) := by
  obtain ⟨k,hk⟩ := flip_spectrum m
  refine ⟨2*k,fun i => ?_⟩
  unfold time
  rw [← Equiv.sum_comp (Equiv.neg F) (fun t => D.f t * χ (t*(2*k-i)))]
  apply Finset.sum_congr rfl
  intro t _
  rw [hk,mul_comm (χ _),mul_assoc,← chi_add]
  change _ = D.f (-t) * χ ((-t)*(2*k-i))
  have e : k*t + t*(2*k+i) = -t*(2*k-i) := by
    have h5 : (5:F) = 0 := by decide
    linear_combination (k*t)*h5
  rw [e]

lemma ft_time (D : Spec) (r t : F) :
    ∑ i, D.time (r+i) * χ (-(t*(r+i))) = 5 * D.f t := by
  refine (Equiv.sum_comp (Equiv.addLeft r) (fun x => D.time x * χ (-(t*x)))).trans ?_
  simp only [time,Finset.sum_mul]
  rw [Finset.sum_comm]
  simp_rw [mul_assoc,← chi_add,show ∀ a x : F, a*x+ -(t*x) = (a-t)*x by intros; ring,
    ← Finset.mul_sum,sum_chi, sub_eq_zero]
  simp [mul_comm]

end Spec

end Q5
