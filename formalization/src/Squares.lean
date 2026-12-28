import Fourier
import Mathlib.Algebra.Field.Subfield.Basic

/-! Descend one quadratic extension at a time. A missing square root gives
a unique decomposition into base and non-base components. The square
condition separates the two, and positivity kills the entire second sum. -/

noncomputable section
open ComplexConjugate
namespace Q5

/-- If u is outside K, a K-linear combination a+b·u returning to K has b=0. -/
lemma independent_unit {K : Subfield ℂ} {u a b : ℂ} (hu : u ∉ K)
    (ha : a ∈ K) (hb : b ∈ K) (h : a+b*u ∈ K) : b=0 := by
  by_contra hn
  apply hu
  have he : u = ((a+b*u)-a)/b := by field_simp; ring
  rw [he]
  exact K.div_mem (K.sub_mem h ha) hb

def quadField (K : Subfield ℂ) (u : ℂ) (hu : u ∉ K) (hs : u^2 ∈ K) : Subfield ℂ where
  carrier := {z | ∃ a ∈ K, ∃ b ∈ K, z = a+b*u}
  zero_mem' := ⟨0,K.zero_mem,0,K.zero_mem,by ring⟩
  one_mem' := ⟨1,K.one_mem,0,K.zero_mem,by ring⟩
  neg_mem' := by
    rintro _ ⟨a,ha,b,hb,rfl⟩
    exact ⟨-a,K.neg_mem ha,-b,K.neg_mem hb,by ring⟩
  add_mem' := by
    rintro _ _ ⟨a,ha,b,hb,rfl⟩ ⟨c,hc,d,hd,rfl⟩
    exact ⟨a+c,K.add_mem ha hc,b+d,K.add_mem hb hd,by ring⟩
  mul_mem' := by
    rintro _ _ ⟨a,ha,b,hb,rfl⟩ ⟨c,hc,d,hd,rfl⟩
    exact ⟨a*c+b*d*u^2,K.add_mem (K.mul_mem ha hc) (K.mul_mem (K.mul_mem hb hd) hs),
      a*d+b*c,K.add_mem (K.mul_mem ha hd) (K.mul_mem hb hc),by ring⟩
  inv_mem' := by
    rintro x ⟨a,ha,b,hb,rfl⟩
    by_cases h : a+b*u = 0
    · exact ⟨0,K.zero_mem,0,K.zero_mem,by rw [h,inv_zero];ring⟩
    have he : a-b*u ≠ 0 := by
      intro he
      have he' : a+(-b)*u ∈ K := by rw [neg_mul,← sub_eq_add_neg,he]; exact K.zero_mem
      have hb0 := neg_eq_zero.mp (independent_unit hu ha (K.neg_mem hb) he')
      subst b
      exact h (by simpa using he)
    let n := a^2-b^2*u^2
    have hn : n ∈ K := K.sub_mem (K.pow_mem ha _) (K.mul_mem (K.pow_mem hb _) hs)
    have hn' : n ≠ 0 := by
      rw [show n=(a+b*u)*(a-b*u) by unfold n;ring]
      exact mul_ne_zero h he
    refine ⟨a/n,K.div_mem ha hn,-b/n,K.div_mem (K.neg_mem hb) hn,?_⟩
    field_simp [h,hn']
    unfold n
    ring

lemma quad_inclusion {K : Subfield ℂ} {u : ℂ} (hn : u ∉ K) (hu : u^2 ∈ K) :
    K ≤ quadField K u hn hu :=
  fun z hz => ⟨z,hz,0,K.zero_mem,by ring⟩

lemma quad_parts {K : Subfield ℂ} {u a b : ℂ} (hn : u ∉ K) (hu : u^2 ∈ K)
    (ha : a ∈ K) (hb : b ∈ K) (he : (a+b*u)^2 ∈ K) : a = 0 ∨ b=0 := by
  have hk : a^2+b^2*u^2 + (2*a*b)*u ∈ K := by
    rw [show a^2+b^2*u^2 + (2*a*b)*u = (a+b*u)^2 by ring]
    exact he
  have h := independent_unit hn (K.add_mem (K.pow_mem ha 2) (K.mul_mem (K.pow_mem hb 2) hu))
    (K.mul_mem (K.mul_mem (by simp : (2:ℂ) ∈ K) ha) hb) hk
  simpa [mul_eq_zero] using h

lemma descend_once (p : Col) (hp : ∀ i, ∃ a : ℝ, 0 ≤ a ∧ p i = a)
    (h1 : ∑ i, p i = 1) {K : Subfield ℂ} (hs : ∀ i, p i ^ 2 ∈ K)
    {u : ℂ} (hn : u ∉ K) (hu : u^2 ∈ K) (h : ∀ i, p i ∈ quadField K u hn hu) :
    ∀ i, p i ∈ K := by
  change ∀ i, ∃ a ∈ K, ∃ b ∈ K, p i=a+b*u at h
  choose a ha b hb e using h
  have hsum : (∑ i, a i)+(∑ i, b i)*u ∈ K := by
    rw [Finset.sum_mul,← Finset.sum_add_distrib]
    simp_rw [← e,h1]
    exact K.one_mem
  have hb0 := independent_unit hn (K.sum_mem fun i _ => ha i) (K.sum_mem fun i _ => hb i) hsum
  have he (i : F) : ∃ c : ℝ, 0 ≤ c ∧ b i*u = c := by
    have hq := hs i
    rw [e] at hq
    rcases quad_parts hn hu (ha i) (hb i) hq with hi|hi
    · have ep := e i
      rw [hi,zero_add] at ep
      rw [← ep]
      exact hp i
    · exact ⟨0,le_rfl,by rw [hi,zero_mul,Complex.ofReal_zero]⟩
  choose c hc hec using he
  have hz : ∑ i, c i = 0 := by
    apply Complex.ofReal_injective
    rw [Complex.ofReal_sum,Complex.ofReal_zero]
    simp_rw [← hec,← Finset.sum_mul,hb0,zero_mul]
  intro i
  have hci := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => hc i)).mp hz i (Finset.mem_univ i)
  rw [e,hec,hci,Complex.ofReal_zero,add_zero]
  exact ha i

lemma descend_squares (p : Col) (hp : ∀ i, ∃ a : ℝ, 0 ≤ a ∧ p i = a)
    (h1 : ∑ i, p i = 1) (K : Subfield ℂ) (hs : ∀ i, p i ^ 2 ∈ K) : ∀ i, p i ∈ K := by
  have aux (s : Finset F) (L : Subfield ℂ) (hsq : ∀ i, p i^2 ∈ L)
      (h : ∀ i, i ∉ s → p i ∈ L) : ∀ i, p i ∈ L := by
    induction s using Finset.induction_on generalizing L with
    | empty => exact fun i => h i (by simp)
    | @insert i s _ ih =>
      by_cases hi : p i ∈ L
      · apply ih L hsq
        intro j hj
        by_cases he : j=i
        · exact he.symm ▸ hi
        · exact h j (by simp [he,hj])
      have le := quad_inclusion hi (hsq i)
      apply descend_once p hp h1 hsq hi (hsq i)
      apply ih _ (fun j => le (hsq j))
      intro j hj
      by_cases he : j=i
      · subst j
        exact ⟨0,L.zero_mem,1,L.one_mem,by ring⟩
      · exact le (h j (by simp [he,hj]))
  exact aux Finset.univ K hs (by simp)

end Q5
