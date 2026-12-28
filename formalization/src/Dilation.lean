import Comparison

/-! Handle the product of the scale and quadratic invariant equal to one.
Changing frequency by a factor of -2 exchanges the two mixed equations
and reduces the negative case to the positive one. -/

noncomputable section
open ComplexConjugate
namespace Q5

lemma cay_inj {a b : ℂ} (ha : a ≠ 1) (hb : b ≠ 1) (he : cay a = cay b) : a=b := by
  unfold cay at he
  rw [div_eq_div_iff (sub_ne_zero.mpr ha) (sub_ne_zero.mpr hb)] at he
  linear_combination -he/2

lemma vanish_cross {x y s : ℂ} (hx : Imag x) (hy : Imag y)
    (hs : s*quad x y = 1)
    (h : (s*x+1)*(x-1)*conj (U x y) + (x+1)*(s*x-1)*U x y = 0) :
    s=1 ∨ y= -x := by
  rw [conj_U hx hy] at h
  have e : (s-1)*(x+y)^2 = 0 := by
    unfold U quad at h
    unfold quad at hs
    linear_combination h/2 + (x^2-1)*hs
  rcases mul_eq_zero.mp e with e|e
  · exact Or.inl (sub_eq_zero.mp e)
  · exact Or.inr (eq_neg_of_add_eq_zero_right (sq_eq_zero_iff.mp e))

namespace Spec
variable {D E : Spec} {s : ℂ}

lemma Ordinary.recip (od : D.Ordinary) (h : D.y = -D.x) : D.b = D.a⁻¹ := by
  apply cay_inj od.2 (by simpa using od.1)
  rw [cay_inv D.pa od.1]
  exact h

lemma tilt_eq (od : D.Ordinary) (oe : E.Ordinary)
    (hx : E.x=s*D.x) (hy : E.y=s*D.y)
    (hu : E.u=D.u) (hv : E.v*U D.x D.y = -D.v*conj (U D.x D.y))
    (hs : s*quad D.x D.y=1) : s = 1 := by
  have hA : E.a * conj (U D.x D.y) + D.a * U D.x D.y = 0 := by
    unfold a
    rw [hu]
    field_simp [D.pv.nz,E.pv.nz]
    linear_combination D.u^2*hv
  have he : (s*D.x+1)*(D.x-1)*conj (U D.x D.y) +
      (D.x+1)*(s*D.x-1)*U D.x D.y = 0 := by
    rw [← hx,← show E.a*(E.x-1) = E.x+1 from cay_back oe.1,
      ← show D.a*(D.x-1) = D.x+1 from cay_back od.1]
    linear_combination (D.x-1)*(E.x-1)*hA
  rcases vanish_cross od.ix od.iy hs he with h|h
  · exact h
  have hc : conj (U D.x D.y) = U D.x D.y := by
    rw [conj_U od.ix od.iy,U,h]
    ring
  rw [hc] at hv hA
  have hev := mul_right_cancel₀ (U_ne od.ix od.iy) hv
  have hb : E.b=D.b := by rw [b,b,hu,hev,neg_sq]
  have hb' := oe.recip (by rw [hy,hx,h,mul_neg])
  rw [od.recip h,hb'] at hb
  rw [inv_injective hb] at hA
  exact (mul_ne_zero D.pa.nz (U_ne od.ix od.iy) (by linear_combination hA/2)).elim

lemma tilt_one (od : D.Ordinary) (oe : E.Ordinary)
    (hx : E.x=s*D.x) (hy : E.y=s*D.y)
    (ht : E.u * T E.x E.y = s * (D.u * T D.x D.y))
    (hu : conj E.v * U E.x E.y = s * (conj D.v * U D.x D.y))
    (hn : s ≠ 0) (hs : s*quad D.x D.y=1) : s=1 := by
  have et : T E.x E.y = s * T D.x D.y := by
    rw [T,hx,hy,quad_scale,T]
    linear_combination (s-1)*hs
  have eu : U E.x E.y = -s * conj (U D.x D.y) := by
    rw [U,hx,hy,quad_scale,conj_U od.ix od.iy]
    linear_combination -(s+1)*hs
  rw [et,mul_left_comm] at ht
  rw [eu,neg_mul,mul_neg,mul_left_comm] at hu
  apply tilt_eq od oe hx hy (mul_right_cancel₀ (T_ne od.ix od.iy) (mul_left_cancel₀ hn ht)) _ hs
  have hv : conj E.v * conj (U D.x D.y) = -(conj D.v * U D.x D.y) := by
    apply mul_left_cancel₀ hn
    linear_combination -hu
  simpa [neg_mul] using congrArg (starRingEnd ℂ) hv

def spin (D : Spec) : Spec where
  f i := D.f (-2*i)
  ph _ := D.ph _
  zero := by rw [mul_zero,D.zero]
  neg i := by rw [mul_neg,D.neg]
lemma spin_u (D : Spec) : D.spin.u = conj D.v := by
  change D.f (-2*1) = _
  rw [mul_one,D.neg]
  rfl
lemma spin_v (D : Spec) : D.spin.v = D.u := by
  change D.f (-2*2) = _
  rw [show (-2:F)*2=1 by decide]
  rfl
lemma spin_a (D : Spec) : D.spin.a = D.b⁻¹ := by
  rw [a,b,spin_u,spin_v,D.pv.cj]
  field_simp [D.pv.nz,D.pu.nz]
lemma spin_b (D : Spec) : D.spin.b = D.a := by
  rw [a,b,spin_u,spin_v,D.pv.cj]
  field_simp [D.pv.nz]
lemma Ordinary.spin (od : D.Ordinary) : D.spin.Ordinary := by
  rw [Ordinary,D.spin_a,D.spin_b]
  exact ⟨by simpa using od.2,od.1⟩
lemma Ordinary.sx (od : D.Ordinary) : D.spin.x = -D.y := by
  rw [x,D.spin_a,cay_inv D.pb od.2,y]
lemma spin_y (D : Spec) : D.spin.y = D.x := by rw [y,D.spin_b,x]
lemma Ordinary.sqrot (od : D.Ordinary) : quad D.spin.x D.spin.y = -quad D.x D.y := by
  rw [od.sx,D.spin_y]; unfold quad; ring
lemma Ordinary.st (od : D.Ordinary) : T D.spin.x D.spin.y = U D.x D.y := by
  rw [T,od.sqrot,od.sx,D.spin_y,U]; ring
lemma Ordinary.su (od : D.Ordinary) : U D.spin.x D.spin.y = conj (T D.x D.y) := by
  rw [U,od.sqrot,od.sx,D.spin_y,conj_T od.ix od.iy]; ring

lemma Match.tilt_neg (m : D.Match E s) (h : s * quad D.x D.y = -1) : s=1 := by
  apply tilt_one m.od.spin m.oe.spin (s := s)
  · rw [m.oe.sx,m.od.sx,m.ys,mul_neg]
  · rw [E.spin_y,D.spin_y,m.xs]
  · rw [E.spin_u,D.spin_u,m.oe.st,m.od.st]
    exact m.vu
  · rw [E.spin_v,D.spin_v,m.oe.su,m.od.su]
    simpa only [map_mul,m.real] using congrArg (starRingEnd ℂ) m.ut
  · exact m.nz
  · rw [m.od.sqrot,mul_neg,h,neg_neg]

lemma Match.either (m : D.Match E s) : D=E ∨ s= -1 := by
  rcases m.alternatives with h|h|h|h
  · exact Or.inl (m.one h)
  · exact Or.inr h
  · exact Or.inl (m.one (tilt_one m.od m.oe m.xs m.ys m.ut m.vu m.nz h))
  · exact Or.inl (m.one (m.tilt_neg h))

end Spec

end Q5
