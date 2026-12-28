import Minors

/-! On a nonsingular plane the first two normalized minors determine a
real scale. Equality of the mixed minors restricts this scale to four
possibilities, including overlaps. -/

noncomputable section
open ComplexConjugate
namespace Q5

lemma quad_scale (s x y : ℂ) : quad (s*x) (s*y) = s^2*quad x y := by
  unfold quad
  ring

lemma scale_real {s x y : ℂ} (hx : Imag x) (hy : Imag y) (he : y = s*x) (hn : x ≠ 0) :
    conj s = s := by
  unfold Imag at *
  rw [he, map_mul,hx,mul_neg,neg_inj] at hy
  exact mul_right_cancel₀ hn hy

namespace Spec
variable {D E : Spec} {s : ℂ}

structure Match (D E : Spec) (s : ℂ) : Prop where
  od : D.Ordinary
  oe : E.Ordinary
  real : conj s = s
  nz : s ≠ 0
  xs : E.x = s * D.x
  ys : E.y = s * D.y
  ut : E.u * T E.x E.y = s * (D.u * T D.x D.y)
  vu : conj E.v * U E.x E.y = s * (conj D.v * U D.x D.y)
  det : ∀ i j, E.gap i j * D.k = s * E.k * D.gap i j

lemma obtain_match {P Q : Col} (hd : D.Fits P Q) (he : E.Fits P Q) (ad : D.Active)
    (ae : E.Active) (hn : ¬D.Singular) : ∃ s, D.Match E s := by
  have he' : ¬ E.Singular := fun hs => hn ((he.spans ae hd).singular hs)
  have od := ordinary_of_regular hn
  have oe := ordinary_of_regular he'
  obtain ⟨c,hc⟩ := (hd.spans ad he).scale
  let s := c*D.k/E.k
  have hscale {v w : ℂ} (h : E.k*v = c*(D.k*w)) : v = s*w := by
    dsimp only [s]
    field_simp [oe.nk]
    linear_combination h
  have e := hc 1 (-1)
  have f := hc 2 (-2)
  rw [od.g11,oe.g11] at e
  rw [od.g22,oe.g22] at f
  have e' := hscale e
  have f' := hscale f
  have hx : E.x = s*D.x := by linear_combination (e'+f')/4
  have hy : E.y = s*D.y := by linear_combination (e'-f')/4
  have hs : conj s = s := by
    by_cases h : D.x = 0
    · have hy' : D.y ≠ 0 := by
        intro hy'
        exact hn ⟨by rw [od.g11,h,hy'];ring,by rw [od.g22,h,hy'];ring⟩
      exact scale_real od.iy oe.iy hy hy'
    · exact scale_real od.ix oe.ix hx h
  have ht := hc 1 2
  have hu := hc 1 (-2)
  rw [od.g12,oe.g12] at ht
  rw [od.g1m,oe.g1m] at hu
  have nz : s ≠ 0 := by
    intro hz
    have h := hscale ht
    rw [hz,zero_mul] at h
    exact mul_ne_zero E.pu.nz (T_ne oe.ix oe.iy) h
  refine ⟨s,od,oe,hs,nz,hx,hy,hscale ht,hscale hu,fun i j => ?_⟩
  rw [hc]
  dsimp only [s]
  field_simp [oe.nk]

lemma Match.hscale (m : D.Match E s) :
    quad E.x E.y = s^2 * quad D.x D.y := by rw [m.xs,m.ys,quad_scale]

lemma Match.alternatives (m : D.Match E s) :
    s = 1 ∨ s = -1 ∨ s * quad D.x D.y = 1 ∨ s * quad D.x D.y = -1 := by
  have h := congrArg sq m.ut
  rw [sq_mul,sq_mul,sq_mul,show sq E.u = 1 from E.pu,show sq D.u = 1 from D.pu,
    one_mul,one_mul,sq,sq,sq,m.real,conj_T m.oe.ix m.oe.iy,conj_T m.od.ix m.od.iy] at h
  unfold T at h
  rw [m.hscale,m.xs,m.ys] at h
  have eq : (s-1)*(s+1)*((s*quad D.x D.y)-1)*((s*quad D.x D.y)+1) = 0 := by
    linear_combination h
  simp only [mul_eq_zero,sub_eq_zero,add_eq_zero_iff_eq_neg] at eq
  exact or_assoc.mp (or_assoc.mp eq)

lemma Match.one (m : D.Match E s) (hs : s=1) : D=E := by
  have ht := m.ut
  have hu := m.vu
  rw [m.xs,m.ys,hs,one_mul,one_mul,one_mul] at ht hu
  apply Spec.ext
  · exact (mul_right_cancel₀ (T_ne m.od.ix m.od.iy) ht).symm
  · exact (starRingEnd ℂ).injective (mul_right_cancel₀ (U_ne m.od.ix m.od.iy) hu).symm

end Spec

end Q5
