import Plane
import Mathlib.Tactic.ComputeDegree

/-! Three distinct phase ratios give an invertible two-by-two minor.
Five distinct ratios would force a quartic to vanish identically and
leave only a monomial rule, incompatible with an injective five-cycle. -/

noncomputable section
open ComplexConjugate
namespace Q5

def neigh (b : Col) (i : F) := b (i-1)*b (i+1)
def ratios (C : Col) : Col := H C 1
def Three (b : Col) : Prop :=
  ∃ x y z, b x ≠ b y ∧ b x ≠ b z ∧ b y ≠ b z

lemma H_neg (C : Col) (r i : F) : H C (-r) i = conj (H C r i) := by
  unfold H
  rw [sub_neg_eq_add, ← sub_eq_add_neg, map_mul, starRingEnd_self_apply, mul_comm]

lemma H_step {C : Col} (h : ∀ i, Phase (C i)) (i : F) :
    H C 2 i = neigh (ratios C) i := by
  unfold neigh ratios H
  rw [show i - 1 - 1 = i - 2 by ring, sub_add_cancel, add_sub_cancel_right,
    show i + 1 + 1 = i + 2 by ring]
  linear_combination -conj (C (i-2)) * C (i+2) * (h i).rev

lemma three_det {a b c : ℂ} (ha : Phase a) (hb : Phase b) (hc : Phase c)
    (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c) :
    (b-a)*(conj c-conj a) - (conj b-conj a)*(c-a) ≠ 0 := by
  rw [ha.cj,hb.cj,hc.cj]
  have eq : (b-a)*(c⁻¹-a⁻¹) - (b⁻¹-a⁻¹)*(c-a) = (b-a)*(c-a)*(c-b)/(a*b*c) := by
    field_simp [ha.nz,hb.nz,hc.nz]
    ring
  rw [eq]
  exact div_ne_zero (mul_ne_zero (mul_ne_zero (sub_ne_zero.mpr hab.symm)
    (sub_ne_zero.mpr hac.symm)) (sub_ne_zero.mpr hbc.symm)) (mul_ne_zero (mul_ne_zero ha.nz hb.nz) hc.nz)

lemma affine_rule {P Q C : Col} (h : ∀ i, Phase (C i)) (hc : Common P Q C)
    (ht : Three (ratios C)) :
    ∃ a b c : ℂ, ∀ i, neigh (ratios C) i = a + b * ratios C i + c * conj (ratios C i) := by
  obtain ⟨x,y,z,hxy,hxz,hyz⟩ := ht
  let f : F → Col := fun i r => H C r i - H C r x
  have hp (i : F) : Phase (H C 1 i) := (h _).star.mul (h _)
  have hn : minor (f y) (f z) 1 (-1) ≠ 0 := by
    simp only [minor,f,H_neg]
    exact three_det (hp x) (hp y) (hp z) hxy hxz hyz
  let b := minor (f y) (f z) 2 (-1) / minor (f y) (f z) 1 (-1)
  let c := minor (f y) (f z) 1 2 / minor (f y) (f z) 1 (-1)
  refine ⟨H C 2 x - b*H C 1 x - c*conj (H C 1 x), b,c,fun i => ?_⟩
  have hh : f i 2 = b * f i 1 + c * f i (-1) := by
    dsimp only [b,c]
    field_simp [hn]
    linear_combination minor_zero (hc y x) (hc z x) (hc i x) 1 (-1) 2
  simp only [f,H_neg] at hh
  rw [← H_step h i]
  unfold ratios
  linear_combination hh


lemma polynomial_top {f : Col} (hinj : Function.Injective f)
    (a b c d e : ℂ)
    (he : ∀ i, a*f i^4 + b*f i^3 + c*f i^2 + d*f i + e = 0) :
    a = 0 ∧ b = 0 := by
  let p : Polynomial ℂ :=
    Polynomial.C a * Polynomial.X^4 + Polynomial.C b * Polynomial.X^3 +
    Polynomial.C c * Polynomial.X^2 + Polynomial.C d * Polynomial.X + Polynomial.C e
  have hp : p = 0 := by
    apply Polynomial.eq_zero_of_natDegree_lt_card_of_eval_eq_zero p hinj
    · intro i
      simpa [p] using he i
    · rw [show Fintype.card F = 5 from ZMod.card _]
      unfold p
      compute_degree!
  constructor
  · have h := congrArg (fun q : Polynomial ℂ => q.coeff 4) hp
    simpa [p,Polynomial.coeff_C_mul_X_pow,Polynomial.coeff_C_mul_X] using h
  · have h := congrArg (fun q : Polynomial ℂ => q.coeff 3) hp
    simpa [p,Polynomial.coeff_C_mul_X_pow,Polynomial.coeff_C_mul_X] using h

lemma affine_extreme {f : Col} (hf : ∀ i, Phase (f i)) (hinj : Function.Injective f)
    {a b c : ℂ} (he : ∀ i, neigh f i = a + b * f i + c * conj (f i)) :
    b * conj c = 0 ∧ (b * conj a + a * conj c) = 0 := by
  apply polynomial_top hinj _ _ (a * conj a + b * conj b + c * conj c - 1)
    (a * conj b + c * conj a) (c * conj b)
  intro i
  have hu : Phase (neigh f i) := (hf _).mul (hf _)
  rw [he] at hu
  have h := hu.rev
  simp only [map_add, map_mul, starRingEnd_self_apply] at h
  rw [(hf i).cj] at h
  field_simp [(hf i).nz] at h
  linear_combination h

lemma no_distinct {f : Col} (hf : ∀ i, Phase (f i))
    {a b c : ℂ} (he : ∀ i, neigh f i = a + b * f i + c * conj (f i)) :
    ¬ Function.Injective f := by
  intro hi
  obtain ⟨h1,h2⟩ := affine_extreme hf hi he
  have hn (i j : F) (h : i ≠ j) : f i ≠ f j := fun e => h (hi e)
  have h0 := he 0
  have hp := he 1
  have hq := he 2
  have hm := he (-1)
  have hr := he (-2)
  simp only [neigh,show (0:F)-1 = -1 by decide,zero_add,sub_self,
    show (1:F)+1=2 by decide,show (2:F)-1=1 by decide,show (2:F)+1 = -2 by decide,
    show (-1:F)-1 = -2 by decide,neg_add_cancel,show (-2:F)-1=2 by decide,
    show (-2:F)+1= -1 by decide] at h0 hp hq hm hr
  rcases mul_eq_zero.mp h1 with hb|hc
  · rw [hb,zero_mul,zero_add] at h2
    rcases mul_eq_zero.mp h2 with ha|hc
    · subst a b
      apply hn (-1) 2 (by decide)
      apply mul_left_cancel₀ (mul_ne_zero (hf 0).nz (hf 1).nz)
      rw [(hf 0).cj] at h0
      rw [(hf 1).cj] at hp
      field_simp [(hf 0).nz] at h0
      field_simp [(hf 1).nz] at hp
      linear_combination h0 - hp
    · have hc' : c = 0 := by simpa using congrArg (starRingEnd ℂ) hc
      subst b c
      apply hn (-1) (-2) (by decide)
      apply mul_right_cancel₀ (hf 1).nz
      linear_combination h0 - hq
  · rw [hc,mul_zero,add_zero] at h2
    have hc' : c = 0 := by simpa using congrArg (starRingEnd ℂ) hc
    rcases mul_eq_zero.mp h2 with hb|ha
    · subst b c
      apply hn (-1) (-2) (by decide)
      apply mul_right_cancel₀ (hf 1).nz
      linear_combination h0 - hq
    · have ha' : a = 0 := by simpa using congrArg (starRingEnd ℂ) ha
      subst a c
      have e1 : f (-1)*f 2 = b^2 := by
        apply mul_left_cancel₀ (hf 0).nz
        linear_combination f (-1)*hp + b*h0
      have e2 : f 2*f 0 = b^2 := by
        apply mul_left_cancel₀ (hf (-2)).nz
        linear_combination f 2*hm + b*hr
      exact hn (-1) 0 (by decide) (mul_right_cancel₀ (hf 2).nz (by linear_combination e1 - e2))

end Q5
