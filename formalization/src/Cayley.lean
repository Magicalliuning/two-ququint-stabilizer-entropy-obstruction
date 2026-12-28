import Parameters

/-! The Cayley parameters used here are purely imaginary. Compared with the
real parameters of the manuscript they are multiplied by -i. This avoids
real/complex casts while preserving the same quadratic invariant. -/

noncomputable section
open ComplexConjugate
namespace Q5

def cay (a : ℂ) := (a+1)/(a-1)
def quad (x y : ℂ) := x^2 - x*y - y^2
def T (x y : ℂ) := 1 + quad x y - x + y
def U (x y : ℂ) := 1 - quad x y + x + y
def scale (a b : ℂ) := ((a-1)*(b-1))^2/(4*a*b)
def Imag (x : ℂ) := conj x = -x

lemma cay_im {a : ℂ} (ha : Phase a) (hne : a ≠ 1) : Imag (cay a) := by
  unfold Imag cay
  rw [map_div₀,map_add,map_sub,map_one,ha.cj]
  have hi : a⁻¹ - 1 ≠ 0 := sub_ne_zero.mpr (by simpa using hne)
  field_simp [ha.nz,hi,sub_ne_zero.mpr hne]
  ring
lemma cay_rel {a : ℂ} (ha : a ≠ 1) : cay a * (a-1) = a+1 :=
  div_mul_cancel₀ _ (sub_ne_zero.mpr ha)
lemma cay_back {a : ℂ} (ha : a ≠ 1) : a * (cay a-1) = cay a+1 := by
  linear_combination cay_rel ha
lemma cay_zero {a : ℂ} (ha : a ≠ 1) : cay a = 0 ↔ a = -1 := by
  constructor
  · intro h
    have e := cay_rel ha
    rw [h,zero_mul] at e
    linear_combination -e
  · rintro rfl
    simp [cay]
lemma cay_inv {a : ℂ} (ha : Phase a) (hne : a ≠ 1) : cay a⁻¹ = -cay a := by
  have h := cay_im ha hne
  unfold Imag cay at h
  rw [map_div₀,map_add,map_sub,map_one,ha.cj] at h
  exact h

lemma Imag.add {x y : ℂ} (hx : Imag x) (hy : Imag y) : Imag (x+y) := by
  unfold Imag at *
  rw [map_add,hx,hy,neg_add]
lemma Imag.neg {x : ℂ} (hx : Imag x) : Imag (-x) := by
  unfold Imag at *
  rw [map_neg,hx]
lemma Imag.ne_one {x : ℂ} (hx : Imag x) : x ≠ 1 := by
  rintro rfl
  norm_num [Imag] at hx
lemma Imag.ne_mone {x : ℂ} (hx : Imag x) : x ≠ -1 := by
  rintro rfl
  norm_num [Imag] at hx
lemma Imag.ne_square {x : ℂ} (hx : Imag x) : x^2 ≠ 1 := by
  intro h
  apply mul_ne_zero (sub_ne_zero.mpr hx.ne_one) (sub_ne_zero.mpr hx.ne_mone)
  linear_combination h

variable {x y : ℂ}
lemma conj_quad (hx : Imag x) (hy : Imag y) : conj (quad x y) = quad x y := by
  unfold Imag at *
  simp only [quad,map_sub,map_pow,map_mul,hx,hy]
  ring
lemma conj_T (hx : Imag x) (hy : Imag y) : conj (T x y) = 1 + quad x y + x - y := by
  simp only [T,map_add,map_sub,map_one,conj_quad hx hy,show conj x = -x from hx,
    show conj y = -y from hy]
  ring
lemma conj_U (hx : Imag x) (hy : Imag y) : conj (U x y) = 1 - quad x y - x - y := by
  simp only [U,map_add,map_sub,map_one,conj_quad hx hy,show conj x = -x from hx,
    show conj y = -y from hy]
  ring
lemma T_ne (hx : Imag x) (hy : Imag y) : T x y ≠ 0 := by
  intro h
  have e := conj_T hx hy
  rw [h,map_zero] at e
  unfold T at h
  have he : x=y := by linear_combination (-e-h)/2
  subst y
  apply hx.ne_square
  unfold quad at h
  linear_combination -h
lemma U_ne (hx : Imag x) (hy : Imag y) : U x y ≠ 0 := by
  intro h
  have e := conj_U hx hy
  rw [h,map_zero] at e
  unfold U at h
  have he : y = -x := by linear_combination (h+e)/2
  subst y
  apply hx.ne_square
  unfold quad at h
  linear_combination -h

lemma scale_ne {a b : ℂ} (ha : Phase a) (hb : Phase b) (hna : a ≠ 1) (hnb : b ≠ 1) :
    scale a b ≠ 0 := div_ne_zero
  (pow_ne_zero _ (mul_ne_zero (sub_ne_zero.mpr hna) (sub_ne_zero.mpr hnb)))
  (mul_ne_zero (mul_ne_zero (by norm_num) ha.nz) hb.nz)
lemma scale_inv {a b : ℂ} (ha : Phase a) (hb : Phase b) : scale a⁻¹ b⁻¹ = scale a b := by
  unfold scale
  field_simp [ha.nz,hb.nz]
  ring

end Q5
