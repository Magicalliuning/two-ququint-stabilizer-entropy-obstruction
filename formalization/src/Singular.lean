import Minors

/-! In a singular plane, the proportionality constants of opposite rows do
not depend on the chosen column basis. Distinct active spectra with the
same constants force signed fifth roots. -/

noncomputable section
open ComplexConjugate
namespace Q5

namespace Spec
variable {D E : Spec} {r s : ℂ}
def Ratio (D : Spec) (i : F) (r : ℂ) : Prop :=
  D.L i = r*D.L (-i) ∧ D.R i = r*D.R (-i)
def Tags (D : Spec) (r s : ℂ) := D.Ratio 1 r ∧ D.Ratio 2 s

lemma tag_unique {r' s' : ℂ} (h : D.Active) (h1 : D.Tags r s) (h2 : D.Tags r' s') :
    r=r' ∧ s=s' := by
  have hn := gap_ne h
  obtain ⟨⟨u,v⟩,⟨w,t⟩⟩ := h1
  obtain ⟨⟨u',v'⟩,⟨w',t'⟩⟩ := h2
  constructor
  · have he : r' * D.gap 1 2 = r * D.gap 1 2 := by
      have hu : r'*D.L 1 = r*D.L 1 := by linear_combination r'*u-r*u'
      have hv : r'*D.R 1 = r*D.R 1 := by linear_combination r'*v-r*v'
      unfold gap minor
      linear_combination D.R 2*hu - D.L 2*hv
    exact (mul_right_cancel₀ hn he).symm
  · have he : s' * D.gap 1 2 = s * D.gap 1 2 := by
      have hw : s'*D.L 2 = s*D.L 2 := by linear_combination s'*w-s*w'
      have ht : s'*D.R 2 = s*D.R 2 := by linear_combination s'*t-s*t'
      unfold gap minor
      linear_combination D.L 1*ht-D.R 1*hw
    exact (mul_right_cancel₀ hn he).symm

lemma Tags.transfer (h : D.Tags r s) (he : E.Fits D.L D.R) : E.Tags r s :=
  ⟨IsPair.propagate he h.1.1 h.1.2,IsPair.propagate he h.2.1 h.2.2⟩

lemma tagsA (h : D.a = 1) : D.Tags (-D.u⁻¹) (-D.u^3) := by
  rw [Tags,Ratio,Ratio,D.L_neg,D.R_neg,D.L_neg,D.R_neg,D.L1,D.R1,D.L2,D.R2]
  simp only [map_mul,map_inv₀,map_sub,map_one,D.pv.cj,D.pu.cj,D.pa.cj,D.pb.cj,
    inv_inv]
  simp [h,D.a_one h,D.b_of_a1 h]
  constructor <;> field_simp [D.pu.nz] <;> ring

lemma tagsB (h : D.b = 1) : D.Tags (-(D.v^3)⁻¹) (-D.v⁻¹) := by
  rw [Tags,Ratio,Ratio,D.L_neg,D.R_neg,D.L_neg,D.R_neg,D.L1,D.R1,D.L2,D.R2]
  simp only [map_mul,map_inv₀,map_sub,map_one,D.pv.cj,D.pu.cj,D.pa.cj,D.pb.cj,
    inv_inv]
  simp [h,D.b_one h,D.a_of_b1 h]
  constructor <;> field_simp [D.pv.nz] <;> ring

lemma tagsM (ha : D.a = -1) (hb : D.b = -1) : D.Tags (D.v^2) ((D.u^2)⁻¹) := by
  rw [Tags,Ratio,Ratio,D.L_neg,D.R_neg,D.L_neg,D.R_neg,D.L1,D.R1,D.L2,D.R2]
  simp only [map_mul,map_inv₀,map_sub,map_one,D.pv.cj,D.pu.cj,D.pa.cj,D.pb.cj,
    inv_inv]
  simp [ha,hb]
  constructor <;> field_simp [D.pv.nz,D.pu.nz]

lemma singular_cases (hs : D.Singular) :
    D.a=1 ∨ D.b=1 ∨ (D.a= -1 ∧ D.b= -1) := by
  by_cases ha : D.a = 1
  · exact Or.inl ha
  by_cases hb : D.b = 1
  · exact Or.inr (Or.inl hb)
  exact Or.inr (Or.inr (hs.mone ⟨ha,hb⟩))

lemma singular_tags (hs : D.Singular) : ∃ r s, D.Tags r s := by
  rcases singular_cases hs with h|h|⟨ha,hb⟩
  · exact ⟨_,_,tagsA h⟩
  · exact ⟨_,_,tagsB h⟩
  · exact ⟨_,_,tagsM ha hb⟩

lemma roots_M (ha : D.a = -1) (hb : D.b = -1) : D.Roots := by
  rw [D.b_of_am ha] at hb
  have h : D.u^10 = 1 := by rw [show 10=5*2 by decide,pow_mul,hb]; norm_num
  refine ⟨h,?_⟩
  rw [D.a_minus ha,Even.neg_pow (by decide : Even 10),← pow_mul,mul_comm,pow_mul,h,one_pow]

lemma roots_of_tag (h : D.Active) (hs : D.Singular) (ht : D.Tags r s)
    (hr : r^5 = 1) (hs' : s^5 = 1) : D.Roots := by
  rcases singular_cases hs with ha|hb|⟨ha,hb⟩
  · rw [(tag_unique h ht (tagsA ha)).1,neg_pow,inv_pow] at hr
    have he : D.u^5 = -1 := by
      have hg : (D.u^5)⁻¹ = -1 := by linear_combination -hr
      simpa using congrArg Inv.inv hg
    have hu : D.u^10 = 1 := by rw [show 10=5*2 by decide,pow_mul,he]; norm_num
    exact ⟨hu,by rw [D.a_one ha,← pow_mul,mul_comm,pow_mul,hu,one_pow]⟩
  · rw [(tag_unique h ht (tagsB hb)).2,neg_pow,inv_pow] at hs'
    have he : D.v^5 = -1 := by
      have hg : (D.v^5)⁻¹ = -1 := by linear_combination -hs'
      simpa using congrArg Inv.inv hg
    have hv : D.v^10 = 1 := by rw [show 10=5*2 by decide,pow_mul,he]; norm_num
    exact ⟨by rw [D.b_one hb,inv_pow,← pow_mul,mul_comm,pow_mul,hv,one_pow,inv_one],hv⟩
  · exact roots_M ha hb

lemma mixed_tags (hd : D.Active) (he : E.Active) (ha : D.a=1) (hb : E.b=1)
    (t : D.Tags r s) (t' : E.Tags r s) : r^5=1 ∧ s^5=1 := by
  obtain ⟨hr,hs⟩ := tag_unique hd t (tagsA ha)
  obtain ⟨hr',hs'⟩ := tag_unique he t' (tagsB hb)
  have huv : D.u = E.v^3 := inv_injective (neg_injective (hr.symm.trans hr'))
  have hvu : E.v = (D.u^3)⁻¹ := by
    simpa using (congrArg Inv.inv (neg_injective (hs'.symm.trans hs)))
  have h10 : D.u^10 = 1 := by
    rw [hvu] at huv
    field_simp [D.pu.nz] at huv
    exact huv
  have h5 : D.u^5 = -1 := by
    have hn : D.u^5 ≠ 1 := fun h => hd ⟨ha,(D.b_of_a1 ha).trans h⟩
    have hz : (D.u^5-1)*(D.u^5+1) = 0 := by linear_combination h10
    exact eq_neg_of_add_eq_zero_left ((mul_eq_zero.mp hz).resolve_left (sub_ne_zero.mpr hn))
  rw [hr,hs,Odd.neg_pow (by decide : Odd 5),Odd.neg_pow (by decide : Odd 5),inv_pow,← pow_mul,show 3*5 = 5*3 by decide,pow_mul,h5]
  norm_num

lemma last_tags (hd : D.Active) (ha : D.a = -1) (hb : D.b = -1)
    (t : D.Tags r s) : r^5=1 ∧ s^5=1 := by
  obtain ⟨hr,hs⟩ := tag_unique hd t (tagsM ha hb)
  obtain ⟨hu,hv⟩ := roots_M ha hb
  rw [hr,hs,inv_pow,← pow_mul,← pow_mul,show 2*5=10 by decide,hu,hv,inv_one]
  exact ⟨rfl,rfl⟩

lemma distinct_tags (hd : D.Active) (he : E.Active) (hs : D.Singular) (hs' : E.Singular)
    (hne : D ≠ E) (t : D.Tags r s) (t' : E.Tags r s) : r^5=1 ∧ s^5=1 := by
  rcases singular_cases hs with ha|hb|⟨ha,hb⟩
  · rcases singular_cases hs' with ha'|hb'|⟨ha',hb'⟩
    · have eq := (tag_unique hd t (tagsA ha)).1.symm.trans (tag_unique he t' (tagsA ha')).1
      have hu : D.u = E.u := inv_injective (neg_injective eq)
      exact (hne (Spec.ext hu (by rw [D.a_one ha,E.a_one ha',hu]))).elim
    · exact mixed_tags hd he ha hb' t t'
    · exact last_tags he ha' hb' t'
  · rcases singular_cases hs' with ha'|hb'|⟨ha',hb'⟩
    · exact mixed_tags he hd ha' hb t' t
    · have eq := (tag_unique hd t (tagsB hb)).2.symm.trans (tag_unique he t' (tagsB hb')).2
      have hv : D.v = E.v := inv_injective (neg_injective eq)
      exact (hne (Spec.ext (by rw [D.b_one hb,E.b_one hb',hv]) hv)).elim
    · exact last_tags he ha' hb' t'
  · exact last_tags hd ha hb t

lemma singular_roots (hd : D.Active) (he : E.Active) (hs : D.Singular)
    (hne : D ≠ E) (h : E.Fits D.L D.R) : D.Roots := by
  obtain ⟨r,s,t⟩ := singular_tags hs
  obtain ⟨hr,hs'⟩ := distinct_tags hd he hs (h.singular hs) hne t (t.transfer h)
  exact roots_of_tag hd hs t hr hs'
end Spec
end Q5
