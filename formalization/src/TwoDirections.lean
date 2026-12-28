import Realization
import RowModel
import Parity
import Squares

/-! Combine the column classification with the full-state identities.
The intrinsic theorem and the explicit five-component row version have
the same hypotheses and conclusion under the coordinate identities. -/

noncomputable section
open ComplexConjugate
namespace Q5

namespace Spec
variable {D : Spec}

lemma Roots.mem (h : D.Roots) (i : F) : D.f i ∈ cyclo := by
  have hm (z : ℂ) (hz : Phase z) (he : z^10=1) : conj z ∈ cyclo := by
    rw [hz.cj]
    exact cyclo.inv_mem (tenth_mem he)
  rcases cases5 i with rfl|rfl|rfl|rfl|rfl
  · rw [D.zero]; exact cyclo.one_mem
  · exact tenth_mem h.1
  · exact tenth_mem h.2
  · rw [D.neg]; exact hm _ D.pv h.2
  · rw [D.neg]; exact hm _ D.pu h.1

lemma Roots.sq_time (h : D.Roots) (j : F) : sq (D.time j) ∈ cyclo := by
  unfold sq time
  rw [map_sum]
  apply cyclo.mul_mem
  · apply cyclo.sum_mem
    intro i _
    rw [map_mul,conj_chi,← D.neg]
    exact cyclo.mul_mem (h.mem _) (chi_mem _)
  · exact cyclo.sum_mem fun i _ => cyclo.mul_mem (h.mem _) (chi_mem _)

end Spec

variable {l : V} {S : Frame l} {z : State} {d : F}

lemma transverse_cyclo (hz : Flat z) (hd : d ≠ 0) (hg : ExactlyTwo (G S z d))
    (hr : (join (G S z d) (K S z d)).rank < 3) (a : Label) (j : F) :
    sq (A S z a j) ∈ cyclo := by
  obtain ⟨D,hD,he⟩ := roots_all hz hd hg hr a
  obtain ⟨i,rfl⟩ := (Equiv.mulLeft₀ d hd).surjective j
  change sq (coeff S z d a i) ∈ cyclo
  rw [he.squared]
  exact cyclo.mul_mem (cyclo.div_mem cyclo.one_mem (by simp)) (hD.sq_time i)

lemma row_cyclo (hu : UnitState z) (hz : Flat z) (hd : d ≠ 0)
    (hg : ExactlyTwo (G S z d)) (hr : (join (G S z d) (K S z d)).rank < 3) :
    ∀ i, A S z 0 i ∈ cyclo := by
  apply descend_squares (A S z 0) _ (unit_rows S hu)
  · intro i
    have h := row_parseval S z i
    rw [show A S z 0 i ^ 2 = (∑ a : Label, sq (A S z a i))/4 by rw [h]; ring]
    apply cyclo.div_mem _ (by simp)
    exact cyclo.sum_mem (fun a _ => transverse_cyclo hz hd hg hr a i)
  · intro i
    rw [A_zero]
    exact ip_self_nonneg _

/-- B-Q5-L2, the two-direction branch. Only two independent directions
in the first table are needed to select distinct active spectra. The
second table enters the argument through its centered columns. -/
theorem twoDirections (z : State) (hu : UnitState z) (hz : Flat z)
    (l : V) (hl : l ≠ 0) (S : Frame l) (d : F) (hd : d ≠ 0)
    (hg : ExactlyTwo (G S z d)) (_hk : ExactlyTwo (K S z d)) :
    3 ≤ (join (G S z d) (K S z d)).rank := by
  by_contra! hr
  have hrow := row_cyclo hu hz hd hg hr
  exact norm_exclusion (cyclo.sum_mem (fun j _ => cyclo.mul_mem (chi_mem j) (hrow j)))
    (vertical_reading S hz hl)

theorem target_verified : Target := twoDirections

/-- Same assertion in actual row coordinates and with set cardinalities for
the two projective direction sets. Existence of coordinates in every direction
and every symplectic frame is supplied by model_exists. -/
theorem twoDirections_in_rows (z : State) (hu : UnitState z) (hz : Flat z)
    (l : V) (hl : l ≠ 0) (S : Frame l) (B : WeylBasis S) (d : F) (hd : d ≠ 0)
    (hg : (directions (B.tableG z d)).ncard = 2)
    (hk : (directions (B.tableK z d)).ncard = 2) :
    3 ≤ (join (B.tableG z d) (B.tableK z d)).rank := by
  rw [B.tableG_eq] at hg
  rw [B.tableK_eq] at hk
  rw [B.tableG_eq,B.tableK_eq]
  exact twoDirections z hu hz l hl S d hd ((exactlyTwo_iff _).mpr hg) ((exactlyTwo_iff _).mpr hk)

end Q5
