import Cyclo

/-! Conjugation equals fourth power modulo two on the generated ring.
Use this twice to halve numerators, then descend on the absolute value
of a nonzero denominator. -/

noncomputable section
open ComplexConjugate
namespace Q5

lemma int_nat (n : ℕ) [n.AtLeastTwo] : (ofNat(n) : ℂ) ∈ integers := integers.natCast_mem n

def Fourth (z : ℂ) : Prop := conj z ∈ integers ∧ ∃ w ∈ integers, conj z - z^4 = 2*w

lemma fourth_int (n : ℤ) : Fourth (algebraMap ℤ ℂ n) := by
  have e : ∃ k : ℤ, n - n^4 = 2*k := by
    rcases Int.even_or_odd n with ⟨k,rfl⟩|⟨k,rfl⟩
    · exact ⟨k-8*k^4,by ring⟩
    · exact ⟨-8*k^4-16*k^3-12*k^2-3*k,by ring⟩
  obtain ⟨k,hk⟩ := e
  unfold Fourth
  change conj (n:ℂ) ∈ integers ∧ ∃ w ∈ integers, conj (n:ℂ) - (n:ℂ)^4 = 2*w
  rw [map_intCast]
  exact ⟨integers.intCast_mem _,k,integers.intCast_mem _,by exact_mod_cast hk⟩

lemma fourth_zeta : Fourth ζ := by
  have e : conj ζ = ζ^4 := by
    rw [← chi_one,conj_chi,chi_one]
    rfl
  exact ⟨e.symm ▸ integers.pow_mem zeta_mem 4,0,integers.zero_mem,by rw [e];ring⟩

lemma fourth_mem {z : ℂ} (hz : z ∈ integers) : Fourth z := by
  induction hz using Algebra.adjoin_induction with
  | mem x hx =>
    rw [Set.mem_singleton_iff] at hx
    exact hx.symm ▸ fourth_zeta
  | algebraMap n => exact fourth_int n
  | add x y hx hy hi hj =>
    obtain ⟨hi,a,ha,he⟩ := hi
    obtain ⟨hj,b,hb,hf⟩ := hj
    unfold Fourth
    rw [map_add]
    refine ⟨integers.add_mem hi hj, a+b-x*y*(2*x^2+3*x*y+2*y^2),?_,?_⟩
    · exact integers.sub_mem (integers.add_mem ha hb) (integers.mul_mem
        (integers.mul_mem hx hy) (integers.add_mem
          (integers.add_mem
            (integers.mul_mem (int_nat _) (integers.pow_mem hx _))
            (integers.mul_mem (integers.mul_mem (int_nat _) hx) hy))
          (integers.mul_mem (int_nat _) (integers.pow_mem hy _))))
    · linear_combination he+hf
  | mul x y hx _ hi hj =>
    obtain ⟨hi,a,ha,he⟩ := hi
    obtain ⟨hj,b,hb,hf⟩ := hj
    unfold Fourth
    rw [map_mul]
    refine ⟨integers.mul_mem hi hj, a*conj y+x^4*b,?_,?_⟩
    · exact integers.add_mem (integers.mul_mem ha hj)
        (integers.mul_mem (integers.pow_mem hx _) hb)
    · linear_combination conj y * he+x^4*hf

lemma sq_mem {y : ℂ} (hy : y ∈ integers) : sq y ∈ integers :=
  integers.mul_mem (fourth_mem hy).1 hy

/-- In the residue ring, conjugation is fourth power. If y times its
conjugate vanishes there then y vanishes, by applying this identity twice. -/
lemma halve {y q : ℂ} (hy : y ∈ integers) (hq : q ∈ integers)
    (he : sq y = 2*q) : ∃ w ∈ integers, y = 2*w := by
  obtain ⟨hb,t,ht,ht'⟩ := fourth_mem hy
  obtain ⟨_,s,hs,hs'⟩ := fourth_mem hb
  rw [starRingEnd_self_apply] at hs'
  refine ⟨s+(conj y)^3*t+4*y*q^3,?_,?_⟩
  · exact integers.add_mem (integers.add_mem hs (integers.mul_mem (integers.pow_mem hb _) ht))
      (integers.mul_mem (integers.mul_mem (int_nat _) hy) (integers.pow_mem hq _))
  · have hcube := congrArg (fun x : ℂ => x^3) he
    unfold sq at hcube
    linear_combination hs' + (conj y)^3*ht' + y*hcube

lemma even_denominator {m : ℤ} {y : ℂ} (hy : y ∈ integers) (h : (m:ℂ)^2 = 26 * sq y) :
    Even m := by
  have hmem : (m:ℂ)^2/2 ∈ integers := by
    rw [h,show 26*sq y / 2 = 13*sq y by ring]
    exact integers.mul_mem (int_nat _) (sq_mem hy)
  obtain ⟨k,hk⟩ := (integral_of_mem hmem).exists_int_iff_exists_rat.mp
    ⟨(m:ℚ)^2/2,by push_cast; rfl⟩
  have he : (m:ℂ)^2 = (k:ℂ)+k := by linear_combination 2*hk
  exact (Int.even_pow' (n:=2) (by decide)).mp ⟨k,by exact_mod_cast he⟩

lemma halve_denominator {m : ℤ} {x : ℂ} (hm : m ≠ 0) (hy : (m:ℂ)*x ∈ integers)
    (h : sq x = 1/26) :
    ∃ k : ℤ, k.natAbs < m.natAbs ∧ k ≠ 0 ∧ (k:ℂ)*x ∈ integers := by
  have he : (m:ℂ)^2 = 26*sq ((m:ℂ)*x) := by rw [sq_mul,h,sq,map_intCast];ring
  obtain ⟨k,rfl⟩ := even_denominator hy he
  refine ⟨k,by omega,by omega,?_⟩
  let y := ((↑(k+k : ℤ) : ℂ) * x)
  have eq : sq y = 2*((k:ℂ)^2-6*sq y) := by
    change ((↑(k+k:ℤ) : ℂ))^2 = 26*sq y at he
    rw [Int.cast_add] at he
    linear_combination -he/2
  have hq : (k:ℂ)^2-6*sq y ∈ integers := integers.sub_mem
    (integers.pow_mem (integers.intCast_mem _) _) (integers.mul_mem (int_nat _) (sq_mem hy))
  obtain ⟨t,ht,hh⟩ := halve hy hq eq
  rw [Int.cast_add] at hh
  rw [show (k:ℂ)*x = t by linear_combination hh/2]
  exact ht

lemma norm_exclusion {x : ℂ} (hx : x ∈ cyclo) (h : sq x = 1/26) : False := by
  change Den x at hx
  obtain ⟨m,hm,hy⟩ := hx
  have aux (n : ℕ) : ∀ k : ℤ, k.natAbs = n → k ≠ 0 → (k:ℂ)*x ∈ integers → False := by
    induction n using Nat.strong_induction_on with
    | h n ih =>
      intro k hk hn hy'
      obtain ⟨j,hj,hj',hz⟩ := halve_denominator hn hy' h
      exact ih _ (hj.trans_eq hk) j rfl hj' hz
  exact aux _ m rfl hm hy

end Q5
