import Statement
import Mathlib.RingTheory.RootsOfUnity.Complex
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Push
import Mathlib.Tactic.ByContra
import Mathlib.Algebra.Field.ZMod

/-! Use complex-valued squared modulus throughout for algebraic cancellations.
The Fourier transform is unscaled. Its inverse includes the factor 1/5. -/

noncomputable section
open ComplexConjugate
namespace Q5

instance prime5 : Fact (Nat.Prime 5) := ⟨by decide⟩

/-- Squared modulus expressed in ℂ, to keep all subsequent identities algebraic. -/
def sq (z : ℂ) : ℂ := conj z * z
def Phase (z : ℂ) : Prop := conj z * z = 1

lemma sq_normSq (z : ℂ) : sq z = ↑(Complex.normSq z) :=
  Complex.normSq_eq_conj_mul_self.symm
lemma sq_mul (x y : ℂ) : sq (x*y) = sq x * sq y := by
  simp only [sq, map_mul]
  ring
lemma sq_div (x y : ℂ) : sq (x/y) = sq x / sq y := by
  simp only [sq, map_div₀]
  ring
lemma Phase.nz {z : ℂ} (h : Phase z) : z ≠ 0 := by
  rintro rfl
  simp [Phase] at h
lemma Phase.rev {z : ℂ} (h : Phase z) : z * conj z = 1 := by rw [mul_comm]; exact h
lemma Phase.cj {z : ℂ} (h : Phase z) : conj z = z⁻¹ :=
  eq_inv_of_mul_eq_one_left h
lemma Phase.mul {z w : ℂ} (hz : Phase z) (hw : Phase w) : Phase (z*w) := by
  change sq (z*w) = 1
  rw [sq_mul, show sq z = 1 from hz, show sq w = 1 from hw, mul_one]
lemma Phase.div {z w : ℂ} (hz : Phase z) (hw : Phase w) : Phase (z/w) := by
  change sq (z/w) = 1
  rw [sq_div, show sq z = 1 from hz, show sq w = 1 from hw, div_one]
lemma Phase.star {z : ℂ} (h : Phase z) : Phase (conj z) := by
  unfold Phase
  rw [starRingEnd_self_apply]
  exact h.rev

lemma prim : IsPrimitiveRoot ζ 5 := by
  simpa [ζ] using Complex.isPrimitiveRoot_exp 5 (by decide)
lemma chi_inj : Function.Injective χ := by
  intro x y h
  exact ZMod.val_injective _ (prim.pow_inj (ZMod.val_lt x) (ZMod.val_lt y) h)
lemma fifth_root {z : ℂ} (h : z^5 = 1) : ∃ k : F, χ k = z := by
  obtain ⟨i, hi, he⟩ := prim.eq_pow_of_pow_eq_one h
  exact ⟨i, by rw [χ, ZMod.val_natCast_of_lt hi, he]⟩
lemma chi_zero : χ 0 = 1 := by simp [χ]
lemma chi_one : χ 1 = ζ := by rw [χ, show (1:F).val = 1 by decide, pow_one]
lemma chi_add (x y : F) : χ (x+y) = χ x * χ y := by
  simp only [χ, ZMod.val_add, ← pow_add]
  simpa only [← prim.eq_orderOf] using pow_mod_orderOf ζ (x.val+y.val)
lemma chi_unit (x : F) : Phase (χ x) := by
  change sq (χ x) = 1
  rw [sq_normSq, Complex.normSq_eq_norm_sq, χ, norm_pow, prim.norm'_eq_one (by decide)]
  simp
lemma chi_ne (x : F) : χ x ≠ 0 := (chi_unit x).nz
lemma conj_chi (x : F) : conj (χ x) = χ (-x) := by
  apply mul_right_cancel₀ (chi_ne x)
  rw [← chi_add, neg_add_cancel, chi_zero]
  exact chi_unit x
lemma chi_eq_one {x : F} : χ x = 1 ↔ x = 0 := by
  rw [← chi_zero, chi_inj.eq_iff]

lemma sum5 (g : F → ℂ) :
    ∑ t, g t = g 0 + g 1 + g 2 + g (-2) + g (-1) := by
  rw [show (Finset.univ : Finset F) = {0,1,2,-2,-1} by decide]
  simp (disch := decide) only [Finset.sum_insert, Finset.sum_singleton]
  ring

lemma sum_chi (a : F) : (∑ t, χ (a*t)) = if a = 0 then 5 else 0 := by
  split_ifs with ha
  · simp [ha, F, ZMod.card, chi_zero]
  · have ht := Equiv.sum_comp (Equiv.addRight (1:F)) (fun t => χ (a*t))
    simp only [Equiv.coe_addRight, mul_add, mul_one, chi_add, ← Finset.sum_mul] at ht
    exact (mul_eq_zero.mp (show (∑ t, χ (a*t)) * (χ a - 1) = 0 by
      rw [mul_sub, ht, mul_one, sub_self])).resolve_right (sub_ne_zero.mpr (mt chi_eq_one.mp ha))

def ft (f : Col) (t : F) : ℂ := ∑ j, f j * χ (-(t*j))
def ift (C : Col) (j : F) : ℂ := (∑ t, C t * χ (t*j)) / 5

lemma inversion (f : Col) (j : F) : ift (ft f) j = f j := by
  unfold ift ft
  simp only [Finset.sum_mul]
  rw [Finset.sum_comm]
  simp_rw [mul_assoc, ← chi_add, show ∀ i t : F, -(t*i)+t*j = (j-i)*t by intros; ring,
    ← Finset.mul_sum, sum_chi, sub_eq_zero]
  simp

end Q5
