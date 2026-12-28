import PhaseLaw

/-! The two-value case uses a binary coloring of the five-cycle. A repeat
in the other cases gives reflection by cancellation of a nonzero phase.
Normalize at its center to get a conjugate-symmetric spectrum. Its columns
L and R are exactly differences of the frequency products H. -/

noncomputable section
open ComplexConjugate
namespace Q5

lemma cases5 (i : F) : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = -2 ∨ i = -1 :=
  (by decide : ∀ i : F, i = 0 ∨ i = 1 ∨ i = 2 ∨ i = -2 ∨ i = -1) i

def Reflects (f : Col) : Prop := ∃ r, ∀ i, f (r+i) = f (r-i)

lemma reflect_pair {f : Col} (r : F)
    (h1 : f (r+1) = f (r-1)) (h2 : f (r+2) = f (r-2)) : Reflects f := by
  refine ⟨r,fun i => ?_⟩
  rcases cases5 i with rfl|rfl|rfl|rfl|rfl
  · simp
  · exact h1
  · exact h2
  · simpa only [sub_neg_eq_add, ← sub_eq_add_neg] using h2.symm
  · simpa only [sub_neg_eq_add, ← sub_eq_add_neg] using h1.symm

lemma binary_five : ∀ a b c d e : Bool,
    (b = e ∧ c = d) ∨ (c = a ∧ d = e) ∨ (d = b ∧ e = a) ∨
    (e = c ∧ a = b) ∨ (a = d ∧ b = c) := by decide

lemma reflect_two {f : Col} (h : ¬ Three f) : Reflects f := by
  classical
  let b := fun i => decide (f i = f 0)
  have hb (i j) (he : b i = b j) : f i = f j := by
    by_contra hn
    by_cases hi : f i = f 0
    · have hj : f j = f 0 := of_decide_eq_true (he.symm.trans (decide_eq_true hi))
      exact hn (hi.trans hj.symm)
    · have hj : f j ≠ f 0 := fun hj => hi (of_decide_eq_true (he.trans (decide_eq_true hj)))
      exact h ⟨i,j,0,hn,hi,hj⟩
  rcases binary_five (b 0) (b 1) (b 2) (b (-2)) (b (-1)) with h0|h1|h2|h3|h4
  · exact reflect_pair 0 (hb 1 (-1) h0.1) (hb 2 (-2) h0.2)
  · exact reflect_pair 1 (hb 2 0 h1.1) (hb (-2) (-1) h1.2)
  · exact reflect_pair 2 (hb (-2) 1 h2.1) (hb (-1) 0 h2.2)
  · exact reflect_pair (-2) (hb (-1) 2 h3.1) (hb 0 1 h3.2)
  · exact reflect_pair (-1) (hb 0 (-2) h4.1) (hb 1 2 h4.2)

lemma repeat_gap {f : Col} (hn : ¬ Function.Injective f) :
    ∃ i, f i = f (i+1) ∨ f i = f (i+2) := by
  unfold Function.Injective at hn
  push Not at hn
  obtain ⟨i,j,hij,hne⟩ := hn
  rcases cases5 (j-i) with h|h|h|h|h
  · exact (hne (sub_eq_zero.mp h).symm).elim
  · exact ⟨i,Or.inl (by rw [show i+1=j by linear_combination -h]; exact hij)⟩
  · exact ⟨i,Or.inr (by rw [show i+2=j by linear_combination -h]; exact hij)⟩
  · exact ⟨j,Or.inr (by rw [show j+2=i by linear_combination h]; exact hij.symm)⟩
  · exact ⟨j,Or.inl (by rw [show j+1=i by linear_combination h]; exact hij.symm)⟩

lemma reflect_repeat {f : Col} (hf : ∀ i, Phase (f i))
    (hn : ¬ Function.Injective f) (he : ∀ i j, f i = f j → neigh f i = neigh f j) :
    Reflects f := by
  obtain ⟨i,hi|hi⟩ := repeat_gap hn
  · have h := he i (i+1) hi
    unfold neigh at h
    rw [add_sub_cancel_right, ← hi, mul_comm (f (i-1))] at h
    have he' := mul_left_cancel₀ (hf i).nz h
    apply reflect_pair (i+3)
    · rw [(by decide : ∀ j : F, j+3+1 = j-1) i,show i+3-1 = i+1+1 by ring]
      exact he'
    · rw [(by decide : ∀ j : F, j+3+2=j) i,show i+3-2 = i+1 by ring]
      exact hi
  · have h := he i (i+2) hi
    unfold neigh at h
    rw [show i+2-1 = i+1 by ring, mul_comm (f (i-1))] at h
    have he' := mul_left_cancel₀ (hf (i+1)).nz h
    apply reflect_pair (i+1)
    · rw [add_sub_cancel_right, show i+1+1 = i+2 by ring]
      exact hi.symm
    · rw [show i+1+2=i+2+1 by ring,show i+1-2=i-1 by ring]
      exact he'.symm

lemma ratio_reflection {P Q C : Col} (h : ∀ i, Phase (C i)) (hc : Common P Q C) :
    Reflects (ratios C) := by
  by_cases ht : Three (ratios C)
  · obtain ⟨a,b,c,he⟩ := affine_rule h hc ht
    have hp (i : F) : Phase (ratios C i) := (h _).star.mul (h _)
    apply reflect_repeat hp (no_distinct hp he)
    intro i j hij
    rw [he,he,hij]
  · exact reflect_two ht


lemma reflected_product {C : Col} (h : ∀ i, Phase (C i)) {r : F}
    (hr : ∀ i, ratios C (r+i) = ratios C (r-i)) (i : F) :
    C (r+i)*C (r-i) = C r ^ 2 := by
  let g := fun j => C (r+j) * C (r-j)
  have he (j : F) : g (j+1) = g (j-1) := by
    have hj := hr j
    simp only [ratios,H,(h _).cj] at hj
    rw [inv_mul_eq_div,inv_mul_eq_div,div_eq_div_iff (h _).nz (h _).nz] at hj
    dsimp only [g]
    rw [← add_assoc,show r-(j+1)=r-j-1 by ring,show r+(j-1)=r+j-1 by ring,
      show r-(j-1)=r-j+1 by ring, mul_comm (C (r+j-1))]
    exact hj
  have hh : g i = g 0 := by
    rcases cases5 i with rfl|rfl|rfl|rfl|rfl
    · rfl
    · exact (he 2).symm.trans (he (-1)).symm
    · exact he 1
    · exact (he (-1)).symm
    · exact (he (-2)).trans (he 1)
  simpa [g,pow_two] using hh

structure Spec where
  f : Col
  ph : ∀ i, Phase (f i)
  zero : f 0 = 1
  neg : ∀ i, f (-i) = conj (f i)

namespace Spec
def u (D : Spec) := D.f 1
def v (D : Spec) := D.f 2
lemma pu (D : Spec) : Phase D.u := D.ph _
lemma pv (D : Spec) : Phase D.v := D.ph _
lemma ext {D E : Spec} (hu : D.u = E.u) (hv : D.v = E.v) : D = E := by
  have hh : D.f = E.f := by
    funext i
    rcases cases5 i with rfl|rfl|rfl|rfl|rfl
    · rw [D.zero,E.zero]
    · exact hu
    · exact hv
    · rw [D.neg,E.neg, show D.f 2 = E.f 2 from hv]
    · rw [D.neg,E.neg, show D.f 1 = E.f 1 from hu]
  cases D; cases E; congr

def L (D : Spec) (t : F) := D.f t ^ 2 - D.f (t-1) * D.f (t+1)
def R (D : Spec) (t : F) := D.f (t-2) * D.f (t+2) - D.f (t-1) * D.f (t+1)
def Fits (D : Spec) (P Q : Col) : Prop := IsPair P Q D.L D.R

lemma fit_of_center (D : Spec) {P Q C : Col} (h : ∀ i, Phase (C i)) (hc : Common P Q C)
    {r : F} (he : ∀ i, C (r+i) = C r * D.f i) : Fits D P Q := by
  have eq (t i : F) : H C t (r+i) = D.f (t-i)*D.f (t+i) := by
    unfold H
    rw [show r+i-t = r+ -(t-i) by ring,show r+i+t=r+(t+i) by ring,he,he,
      D.neg,map_mul,starRingEnd_self_apply]
    have hu : conj (C r) * C r = 1 := h r
    linear_combination D.f (t-i) * D.f (t+i) * hu
  constructor
  · have h1 := hc (r+0) (r+1)
    simp only [eq] at h1
    simp only [sub_zero,add_zero,← pow_two] at h1
    exact h1
  · have h2 := hc (r+2) (r+1)
    simp only [eq] at h2
    exact h2

end Spec

lemma normalize_common {P Q C : Col} (h : ∀ i, Phase (C i)) (hc : Common P Q C) :
    ∃ (D : Spec) (r : F), D.Fits P Q ∧ ∀ i, C (r+i) = C r * D.f i := by
  obtain ⟨r,hr⟩ := ratio_reflection h hc
  have he (i : F) : C (r+ -i) / C r = conj (C (r+i) / C r) := by
    rw [map_div₀,(h _).cj,(h _).cj, ← sub_eq_add_neg]
    field_simp [(h _).nz]
    linear_combination reflected_product h hr i
  let D : Spec := ⟨fun i => C (r+i) / C r, fun i => (h _).div (h _),
    by simp [(h r).nz], he⟩
  have hd (i : F) : C (r+i) = C r * D.f i := by
    dsimp only [D]
    field_simp [(h r).nz]
  exact ⟨D,r,D.fit_of_center h hc hd,hd⟩

end Q5
