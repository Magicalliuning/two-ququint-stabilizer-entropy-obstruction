import TimePlane

/-! Exclude a negative determinant reflection. The homogeneous identity in
vanish_products uses both column sums and the even and odd minor equations.
The remaining zero cases give a weighted square identity, contradicting a ≠ 1. -/

noncomputable section
open ComplexConjugate
namespace Q5

lemma vanish_products {a b c d e : ℂ}
    (n : a^2+b^2+c^2+d^2+e^2=25)
    (p : b*e+a*c+b*d+c*e+a*d=0)
    (q : c*d+d*e+a*e+a*b+b*c=0)
    (e1 : b*e*(d*e+b*c)-c*d*(a*c+a*d)=0)
    (e2 : b*e*(a*e+a*b)-c*d*(b*d+c*e)=0)
    (o : (a*c-a*d)*(a*e-a*b)-(b*d-c*e)*(d*e-b*c)=0) :
    b*e=0 ∧ c*d=0 := by
  have h : b*e*(c*d)=0 := by
    linear_combination
      ((b*e+c*d)*((b*d+c*e+b*e)*q - (c*d+a*(b+e))*p - e1) +
        (b*e-c*d)*o + 2*a^2*(b*e*q - e2) - 2*b*e*c*d*n)/50
  rcases mul_eq_zero.mp h with hb|hc
  · refine ⟨hb,?_⟩
    by_contra hn
    rw [hb,zero_mul,zero_sub,neg_eq_zero] at e2
    have hcd := (mul_eq_zero.mp e2).resolve_left hn
    obtain ⟨hcn,hdn⟩ := mul_ne_zero_iff.mp hn
    rcases mul_eq_zero.mp hb with h|h
    · subst b
      rw [zero_mul,zero_add] at hcd
      have he := (mul_eq_zero.mp hcd).resolve_left hcn
      subst e
      exact hn (by simpa using q)
    · subst e
      rw [mul_zero,add_zero] at hcd
      have hb' := (mul_eq_zero.mp hcd).resolve_right hdn
      subst b
      exact hn (by simpa using q)
  · refine ⟨?_,hc⟩
    by_contra hn
    rw [hc,zero_mul,sub_zero] at e1
    have hbe := (mul_eq_zero.mp e1).resolve_left hn
    obtain ⟨hbn,hen⟩ := mul_ne_zero_iff.mp hn
    rcases mul_eq_zero.mp hc with h|h
    · subst c
      rw [mul_zero,add_zero] at hbe
      have hd := (mul_eq_zero.mp hbe).resolve_right hen
      subst d
      exact hn (by simpa using p)
    · subst d
      rw [zero_mul,zero_add] at hbe
      have hc' := (mul_eq_zero.mp hbe).resolve_left hbn
      subst c
      exact hn (by simpa using p)

lemma few (x y z : ℂ) (h : x*y=0) (e : y*z+x*z=0) : y*z=0 ∧ x*z=0 := by
  rcases mul_eq_zero.mp h with h|h
  · subst x; simp_all
  · subst y; simp_all

lemma weighted_square {a b c d e : ℂ}
    (hb : b*e=0) (hc : c*d=0)
    (p : b*e+a*c+b*d+c*e+a*d=0)
    (q : c*d+d*e+a*e+a*b+b*c=0)
    (w x y z t : ℂ) :
    (a*w+b*x+c*y+d*z+e*t)^2 =
    (a+b+c+d+e)*(a*w^2+b*x^2+c*y^2+d*z^2+e*t^2) := by
  rcases mul_eq_zero.mp hb with h|h <;> rcases mul_eq_zero.mp hc with k|k
  · subst b c
    have hp : a*d=0 := by simpa using p
    obtain ⟨hde,hae⟩ := few a d e hp (by simpa using q)
    linear_combination -(w-z)^2*hp - (z-t)^2*hde - (w-t)^2*hae
  · subst b d
    have hq : a*e=0 := by simpa using q
    obtain ⟨hec,hac⟩ := few a e c hq (by linear_combination p)
    linear_combination -(w-t)^2*hq - (t-y)^2*hec - (w-y)^2*hac
  · subst e c
    have hq : a*b=0 := by simpa using q
    obtain ⟨hbd,had⟩ := few a b d hq (by linear_combination p)
    linear_combination -(w-x)^2*hq - (x-z)^2*hbd - (w-z)^2*had
  · subst e d
    have hp : a*c=0 := by simpa using p
    obtain ⟨hcb,hab⟩ := few a c b hp (by linear_combination q)
    linear_combination -(w-y)^2*hp - (y-x)^2*hcb - (w-x)^2*hab


def symprod (f : Col) (d i : F) := f (i-d)*f (i+d)

lemma rigidity (f : Col)
    (n : ∑ i, symprod f 0 i = 25)
    (p : ∑ i, symprod f 1 i = 0) (q : ∑ i, symprod f 2 i = 0)
    (h : ∀ i j, minor (symprod f 1) (symprod f 2) (-i) (-j) =
      -minor (symprod f 1) (symprod f 2) i j) (w : Col) :
    (∑ i, f i * w i)^2 = (∑ i, f i)*(∑ i, f i * w i^2) := by
  let a := f 0
  let b := f 1
  let c := f 2
  let d := f (-2)
  let e := f (-1)
  rw [sum5] at n p q
  change a*a+b*b+c*c+d*d+e*e=25 at n
  change e*b+a*c+b*d+c*e+d*a=0 at p
  change d*c+e*d+a*e+b*a+c*b=0 at q
  have h1 := h 0 1
  have h2 := h 0 2
  have h3 := h 1 2
  have h4 := h 1 (-2)
  change e*b*(c*b)-d*a*(d*c) = -(e*b*(e*d)-a*c*(d*c)) at h1
  change e*b*(b*a)-c*e*(d*c) = -(e*b*(a*e)-b*d*(d*c)) at h2
  change d*a*(b*a)-c*e*(c*b) = -(a*c*(a*e)-b*d*(e*d)) at h3
  change d*a*(a*e)-b*d*(c*b) = -(a*c*(b*a)-c*e*(e*d)) at h4
  have hp : b*e+a*c+b*d+c*e+a*d=0 := by linear_combination p
  have hq : c*d+d*e+a*e+a*b+b*c=0 := by linear_combination q
  obtain ⟨hb,hc⟩ := vanish_products (by linear_combination n) hp hq
    (by linear_combination h1) (by linear_combination h2) (by linear_combination h3-h4)
  rw [sum5,sum5,sum5]
  exact weighted_square hb hc hp hq (w 0) (w 1) (w 2) (w (-2)) (w (-1))

namespace Spec

lemma Match.impossible {D E : Spec} (m : D.Match E (-1)) : False := by
  obtain ⟨r,hr⟩ := shifted_reflection m
  let f := fun i => D.time (r+i)
  have he (d i : F) : symprod f d i = D.product d (r+i) := by
    simp only [symprod, f, product, add_sub_assoc,add_assoc]
  have hn (d : F) : ∑ i, symprod f d i = if d=0 then 25 else 0 := by
    simp_rw [he,D.sum_product]
  have hf (i j : F) : minor (symprod f 1) (symprod f 2) (-i) (-j) =
      -minor (symprod f 1) (symprod f 2) i j := by
    simp only [minor,he,← sub_eq_add_neg]
    exact mirror_minor m r hr i j
  let w := fun i => χ (-(r+i))
  have hu : (∑ i, f i * w i) = 5*D.u := by
    simpa only [one_mul,f,w,u] using D.ft_time r 1
  have hv : (∑ i, f i * w i ^ 2) = 5*D.v := by
    have e (i : F) : w i ^ 2 = χ (-(2*(r+i))) := by
      unfold w
      rw [pow_two,← chi_add]
      congr 1
      ring
    simp_rw [e]
    exact D.ft_time r 2
  have hs : (∑ i, f i) = 5 := by
    simpa only [zero_mul,neg_zero,chi_zero,mul_one,D.zero] using D.ft_time r 0
  have H := rigidity f (by simpa using hn 0) (by simpa using hn 1)
    (by simpa [show (2:F) ≠ 0 by decide] using hn 2) hf w
  rw [hu,hv,hs] at H
  apply m.od.1
  apply (div_eq_one_iff_eq D.pv.nz).mpr
  linear_combination H/25

lemma regular_unique {P Q : Col} {D E : Spec} (hd : D.Fits P Q) (he : E.Fits P Q)
    (ad : D.Active) (ae : E.Active) (hn : ¬D.Singular) : D=E := by
  obtain ⟨s,m⟩ := obtain_match hd he ad ae hn
  rcases m.either with eq|h
  · exact eq
  · subst s
    exact m.impossible.elim

end Spec

end Q5
