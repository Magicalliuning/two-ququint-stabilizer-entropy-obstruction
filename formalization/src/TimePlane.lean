import Mirror

/-! Transport the minor relation to physical rows. The same right-hand
change of columns is used for both spectra, so no division by its
determinant is required. -/

noncomputable section
open ComplexConjugate
namespace Q5

def back (f : Col) (s : F) : ℂ := ∑ t, f t * χ (2*t*s)
lemma minor_back (f g : Col) (s t : F) :
    minor (back f) (back g) s t =
    ∑ i, ∑ j, minor f g i j * (χ (2*i*s) * χ (2*j*t)) := by
  unfold minor back
  rw [mul_comm (∑ x, f x * χ (2*x*t)) _]
  simp only [Finset.sum_mul]
  simp only [Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  ring

namespace Spec
variable {D E : Spec}

def product (D : Spec) (d s : F) : ℂ := D.time (s-d) * D.time (s+d)
def block (D : Spec) (d t : F) : ℂ :=
  ∑ i, D.f (t-i)*D.f (t+i) * χ (2*d*i)

lemma product_back (D : Spec) (d : F) : D.product d = back (D.block d) := by
  funext s
  unfold product time back block
  simp_rw [Finset.sum_mul,Finset.mul_sum]
  let g := fun p : F × F => D.f p.1 * χ (p.1*(s-d)) * (D.f p.2 * χ (p.2*(s+d)))
  change (∑ i, ∑ j, g (i,j)) = _
  rw [← Fintype.sum_prod_type g, ← Equiv.sum_comp ends g,Fintype.sum_prod_type,Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro t _
  apply Finset.sum_congr rfl
  intro i _
  dsimp [g,ends]
  have h : (t-i)*(s-d)+(t+i)*(s+d) = 2*d*i + 2*t*s := by ring
  calc
    _ = D.f (t-i)*D.f (t+i)*χ ((t-i)*(s-d)+(t+i)*(s+d)) := by rw [chi_add];ring
    _ = _ := by rw [h,chi_add];ring

lemma sum_product (D : Spec) (r d : F) :
    ∑ i, D.product d (r+i) = if d=0 then 25 else 0 := by
  refine (Equiv.sum_comp (Equiv.addLeft r) (D.product d)).trans ?_
  rw [D.product_back]
  unfold back
  rw [Finset.sum_comm]
  have h (t : F) : 2*t = 0 ↔ t=0 := by simp [show (2:F) ≠ 0 by decide]
  simp_rw [← Finset.mul_sum,sum_chi,h]
  simp only [mul_ite,mul_zero,Finset.sum_ite_eq',Finset.mem_univ,if_true]
  have he (i : F) : D.f (0-i)*D.f (0+i) = 1 := by
    rw [zero_sub,zero_add,D.neg]
    exact D.ph i
  simp only [block,he,one_mul,sum_chi,h]
  split <;> norm_num

def weight (d : F) := χ (2*d*2) + χ (2*d*(-2))

lemma block_pair (D : Spec) {d : F} (hd : d ≠ 0) (t : F) :
    D.block d t = D.L t + weight d * D.R t := by
  have hz : (∑ i, χ (2*d*i)) = 0 := by
    rw [sum_chi,if_neg (mul_ne_zero (by decide) hd)]
  rw [sum5,mul_zero,chi_zero] at hz
  unfold block L R weight
  rw [sum5]
  simp only [mul_zero,chi_zero,sub_zero,add_zero,mul_one,sub_neg_eq_add,← sub_eq_add_neg]
  rw [mul_one] at hz
  linear_combination D.f (t-1)*D.f (t+1)*hz

lemma product_pair (D : Spec) {d : F} (hd : d ≠ 0) (s : F) :
    D.product d s = back D.L s + weight d * back D.R s := by
  rw [D.product_back]
  simp_rw [back,D.block_pair hd,add_mul,mul_assoc,Finset.sum_add_distrib,← Finset.mul_sum]

def wg (D : Spec) := minor (D.product 1) (D.product 2)

lemma wg_eq (D : Spec) (i j : F) : D.wg i j =
    (weight 2 - weight 1) * minor (back D.L) (back D.R) i j := by
  simp only [wg, minor,D.product_pair (show (1:F) ≠ 0 by decide),
    D.product_pair (show (2:F) ≠ 0 by decide)]
  ring

lemma Match.wg_flip (m : D.Match E (-1)) (i j : F) : E.wg i j = -D.wg i j := by
  rw [E.wg_eq,D.wg_eq,minor_back,minor_back]
  simp only [← gap_def, m.flip_det,neg_mul,Finset.sum_neg_distrib,mul_neg]
where
  gap_def (D : Spec) (i j : F) : D.gap i j = minor D.L D.R i j := rfl

lemma mirror_row (r : F) (hr : ∀ i, E.time (r+i) = D.time (r-i)) (i d : F) :
    E.product d (r+i) = D.product d (r-i) := by
  unfold product
  rw [show r+i-d=r+(i-d) by ring,add_assoc,hr,hr,
    show r-(i-d)=r-i+d by ring,show r-(i+d)=r-i-d by ring,mul_comm]

lemma mirror_minor (m : D.Match E (-1)) (r : F)
    (hr : ∀ i, E.time (r+i) = D.time (r-i)) (i j : F) :
    D.wg (r-i) (r-j) = -D.wg (r+i) (r+j) := by
  rw [← m.wg_flip]
  simp only [wg,minor,mirror_row r hr]

end Spec

end Q5
