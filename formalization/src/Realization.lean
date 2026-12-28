import Coordinates
import Opposite
import Singular

/-! Divide the row sequence by its nonzero Fourier reading at zero.
Reintroducing scale and modulation yields the common squared factor 1/650
for unscaled inverse sums. A zero pair is treated separately. -/

noncomputable section
open ComplexConjugate
namespace Q5

namespace Spec
def Realizes (D : Spec) (f : Col) : Prop :=
  ∃ (c : ℂ) (r : F), sq c = 1/650 ∧ ∀ i, f i = c*χ (r*i)*D.time i

lemma realizes_of_normalized {D : Spec} {f : Col} {r : F}
    (h : ∀ t, sq (ft f t) = 1/26)
    (he : ∀ i, ft (normalized f) (r+i) = ft (normalized f) r * D.f i) : D.Realizes f := by
  let k := ft (normalized f) r
  have hk : sq k = 1 := ft_normalized h r
  have hn : ft f 0 ≠ 0 := by
    intro hn
    have hz := h 0
    rw [hn] at hz
    norm_num [sq] at hz
  refine ⟨ft f 0*k/5,r,?_,fun j => ?_⟩
  · rw [sq_div,sq_mul,h,hk]
    norm_num [sq,map_ofNat]
  have hh := inversion (normalized f) j
  rw [ift,← Equiv.sum_comp (Equiv.addLeft r)
    (fun t => ft (normalized f) t * χ (t*j))] at hh
  simp only [Equiv.coe_addLeft,he,add_mul,chi_add] at hh
  have hf : f j = ft f 0 * normalized f j := by
    unfold normalized
    field_simp [hn]
  rw [hf,← hh]
  unfold time
  rw [← mul_div_assoc,Finset.mul_sum,Finset.mul_sum,div_eq_mul_inv,Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  dsimp [k]
  ring

lemma Realizes.squared {D : Spec} {f : Col} (h : D.Realizes f) (i : F) :
    sq (f i) = 1/650 * sq (D.time i) := by
  obtain ⟨c,r,hc,he⟩ := h
  rw [he,sq_mul,sq_mul,hc,show sq (χ (r*i)) = 1 from chi_unit _,mul_one]

lemma Realizes.adjacent {D : Spec} {f : Col} (h : D.Realizes f) :
    ∃ r, ∀ i, conj (f i) * f (i+1) =
      1/650 * χ r * (conj (D.time i) * D.time (i+1)) := by
  obtain ⟨c,r,hc,he⟩ := h
  refine ⟨r,fun i => ?_⟩
  rw [he,he,map_mul,map_mul,conj_chi,← hc]
  have ht : χ (-(r*i))*χ (r*(i+1)) = χ r := by
    rw [← chi_add,show -(r*i)+r*(i+1)=r by ring]
  unfold sq
  linear_combination conj c*c*conj (D.time i)*D.time (i+1)*ht

lemma inactive_character {D : Spec} (h : ¬D.Active) : ∃ k, ∀ t, D.f t = χ (k*t) := by
  obtain ⟨ha,hb⟩ := not_not.mp h
  obtain ⟨k,hk⟩ := fifth_root ((D.b_of_a1 ha).symm.trans hb)
  have h1 : D.f 1 = χ (k*1) := by rw [mul_one,hk]; rfl
  have h2 : D.f 2 = χ (k*2) := by
    change D.v = _
    rw [D.a_one ha,show k*2=k+k by ring,chi_add,hk,pow_two]
  have hn (t) (he : D.f t = χ (k*t)) :
      D.f (-t) = χ (k*(-t)) := by rw [D.neg,he,conj_chi,mul_neg]
  refine ⟨k,fun t => ?_⟩
  rcases cases5 t with rfl|rfl|rfl|rfl|rfl
  · simp [D.zero,chi_zero]
  · exact h1
  · exact h2
  · exact hn 2 h2
  · exact hn 1 h1

lemma inactive_adjacent {D : Spec} (h : ¬D.Active) (i : F) :
    conj (D.time i)*D.time (i+1) = 0 := by
  obtain ⟨k,hk⟩ := inactive_character h
  have ht (j : F) : D.time j = if k+j=0 then 5 else 0 := by
    simp only [time,hk,← chi_add,show ∀ t, k*t+t*j = (k+j)*t by intros; ring,sum_chi]
  rw [ht,ht,← add_assoc]
  split_ifs with he he' <;> simp_all

end Spec

variable {l : V} {S : Frame l} {z : State} {d : F}

lemma joint_spectra (hz : Flat z) (hd : d ≠ 0) (hg : ExactlyTwo (G S z d))
    (hr : (join (G S z d) (K S z d)).rank < 3) :
    ∃ (P Q : Col) (D : Label → Spec), ∀ a,
      (D a).Fits P Q ∧ (D a).Realizes (coeff S z d a) := by
  obtain ⟨P,Q,hp,hq⟩ := low_rank hg hr
  refine ⟨fun r => ft (P ∘ changeRow d) (2*r),fun r => ft (Q ∘ changeRow d) (2*r),?_⟩
  have h (a : Label) := normalize_common (ft_normalized (ft_coeff S hz hd a)) (common_coeff hp hq a)
  choose D r he using h
  exact ⟨D,fun a => ⟨(he a).1,Spec.realizes_of_normalized (ft_coeff S hz hd a) (he a).2⟩⟩

lemma realizes_G {a : Label} {D : Spec} (he : D.Realizes (coeff S z d a)) :
    ∃ r, ∀ i, G S z d a (d*i) =
      1/650 * χ r * (conj (D.time i) * D.time (i+1)) := by
  obtain ⟨r,hr⟩ := he.adjacent
  refine ⟨r,fun i => ?_⟩
  simpa only [G,coeff,mul_add,mul_one] using hr i

lemma active_of_nonzero {a : Label} {D : Spec} (hd : d ≠ 0)
    (he : D.Realizes (coeff S z d a)) (h : G S z d a ≠ 0) : D.Active := by
  by_contra hn
  obtain ⟨r,hr⟩ := realizes_G he
  apply h
  funext j
  obtain ⟨i,rfl⟩ := (Equiv.mulLeft₀ d hd).surjective j
  change G S z d a (d*i) = 0
  rw [hr,Spec.inactive_adjacent hn,mul_zero]

lemma distinct_of_nonprop {a b : Label} {D E : Spec} (hd : d ≠ 0)
    (ha : D.Realizes (coeff S z d a)) (hb : E.Realizes (coeff S z d b))
    (hne : ∀ k : ℂ, G S z d b ≠ k • G S z d a) : D ≠ E := by
  rintro rfl
  obtain ⟨r,hr⟩ := realizes_G ha
  obtain ⟨s,hs⟩ := realizes_G hb
  apply hne (χ s / χ r)
  funext j
  obtain ⟨i,rfl⟩ := (Equiv.mulLeft₀ d hd).surjective j
  change G S z d b (d*i) = χ s / χ r * G S z d a (d*i)
  rw [hr,hs]
  field_simp [chi_ne r]

lemma roots_all (hz : Flat z) (hd : d ≠ 0) (hg : ExactlyTwo (G S z d))
    (hr : (join (G S z d) (K S z d)).rank < 3) (a : Label) :
    ∃ D : Spec, D.Roots ∧ D.Realizes (coeff S z d a) := by
  obtain ⟨P,Q,D,h⟩ := joint_spectra hz hd hg hr
  refine ⟨D a,?_,(h a).2⟩
  by_cases ha : (D a).Active
  · obtain ⟨b,c,hb,hc,hne,_⟩ := hg
    have hbc := distinct_of_nonprop hd (h b).2 (h c).2 hne
    have he : ∃ i, (D i).Active ∧ D a ≠ D i := by
      by_cases he : D a = D b
      · exact ⟨c,active_of_nonzero hd (h c).2 hc,he.symm ▸ hbc⟩
      · exact ⟨b,active_of_nonzero hd (h b).2 hb,he⟩
    obtain ⟨i,hi,hne'⟩ := he
    have hs : (D a).Singular := by
      by_contra hn
      exact hne' (Spec.regular_unique (h a).1 (h i).1 ha hi hn)
    exact Spec.singular_roots ha hi hs hne' ((h a).1.spans ha (h i).1)
  · exact Spec.roots_of_inactive ha

end Q5
