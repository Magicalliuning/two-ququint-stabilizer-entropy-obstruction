import Plane
import Weyl

/-! Normalize the original step d by a common permutation. With centers
s, the first endpoints are s-3 and s+3. The shifted second table starts
at s-1. Opposite horizontal labels supply the reversed products. -/

noncomputable section
open ComplexConjugate
namespace Q5

variable {l : V} {S : Frame l} {z : State} {d : F} {P Q : Col}

def coeff (S : Frame l) (z : State) (d : F) (a : Label) (i : F) := A S z a (d*i)
def reflectLabel (a : Label) : Label := ⟨-a.val,neg_ne_zero.mpr a.property⟩
def changeRow (d s : F) := d*(s-3)

lemma ft_coeff (S : Frame l) (hz : Flat z) (hd : d ≠ 0) (a : Label) (t : F) :
    sq (ft (coeff S z d a) t) = 1/26 := by
  have h := transverse_reading S hz a (-t/d)
  rw [← Equiv.sum_comp (Equiv.mulLeft₀ d hd) (fun j => χ (j*(-t/d)) * A S z a j)] at h
  have e (i : F) : (d*i)*(-t/d) = -(t*i) := by field_simp
  change sq (∑ i, χ ((d*i)*(-t/d)) * A S z a (d*i)) = 1/26 at h
  simp only [e] at h
  simp only [ft,coeff,mul_comm (A S z a.val _)]
  exact h

lemma centered_G (S : Frame l) (z : State) (d : F) (a : Label) (s : F) :
    centered (coeff S z d a) 3 s = G S z d a (changeRow d s) := by
  unfold centered coeff G changeRow
  have h5 : (5 : F) = 0 := by decide
  rw [show d * (s+3) = d * (s-3) + d by linear_combination d*h5]
lemma centered_K (S : Frame l) (z : State) (d : F) (a : Label) (s : F) :
    centered (coeff S z d a) 1 s = K S z d a (changeRow d s) := by
  unfold centered coeff K G changeRow
  rw [show d*(s-1) = d*(s-3)+2*d by ring,show d*(s+1)=d*(s-3)+2*d+2*d by ring]

lemma centered_neg (S : Frame l) (z : State) (d : F) (a : Label) (i : F) :
    centered (coeff S z d a) (-i) = centered (coeff S z d (reflectLabel a)) i := by
  funext s
  simp only [centered,coeff,reflectLabel,A_neg,starRingEnd_self_apply,sub_neg_eq_add,
    ← sub_eq_add_neg,mul_comm]

lemma centered_plane (hp : ∀ a, InPlane P Q (G S z d a)) (hq : ∀ a, InPlane P Q (K S z d a))
    (a : Label) (i : F) (hi : i ≠ 0) :
    InPlane (P ∘ changeRow d) (Q ∘ changeRow d) (centered (coeff S z d a) i) := by
  have hG (b : Label) : InPlane (P ∘ changeRow d) (Q ∘ changeRow d)
      (centered (coeff S z d b) 3) := by
    rw [funext (centered_G S z d b)]
    exact (hp b).changeIndex (changeRow d)
  have hK (b : Label) : InPlane (P ∘ changeRow d) (Q ∘ changeRow d)
      (centered (coeff S z d b) 1) := by
    rw [funext (centered_K S z d b)]
    exact (hq b).changeIndex (changeRow d)
  have all : ∀ j : F, j=0 ∨ j=3 ∨ j=1 ∨ j= -3 ∨ j= -1 := by decide
  rcases all i with rfl|rfl|rfl|rfl|rfl
  · exact (hi rfl).elim
  · exact hG a
  · exact hK a
  · rw [centered_neg]; exact hG _
  · rw [centered_neg]; exact hK _

def normalized (f : Col) (i : F) := f i / ft f 0

lemma ft_normalized {f : Col} (h : ∀ t, sq (ft f t) = 1/26) (t : F) :
    Phase (ft (normalized f) t) := by
  have e : ft (normalized f) t = ft f t / ft f 0 := by
    simp only [ft,normalized,div_eq_mul_inv,Finset.sum_mul]
    exact Finset.sum_congr rfl fun i _ => by ring
  change sq (ft (normalized f) t) = 1
  rw [e,sq_div,h,h]
  norm_num

lemma common_coeff (hp : ∀ a, InPlane P Q (G S z d a)) (hq : ∀ a, InPlane P Q (K S z d a))
    (a : Label) :
    Common (fun r => ft (P ∘ changeRow d) (2*r)) (fun r => ft (Q ∘ changeRow d) (2*r))
      (ft (normalized (coeff S z d a))) := by
  apply common_of_centered
  intro i hi
  let f := coeff S z d a
  have he : centered (normalized f) i = fun s => (sq (ft f 0))⁻¹ * centered f i s := by
    funext s
    simp only [centered,normalized,map_div₀,sq]
    ring
  rw [he]
  exact (centered_plane hp hq a i hi).scale _

end Q5
