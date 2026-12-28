import VectorRows
import Mathlib.Data.Set.Card

/-! Count actual nonzero complex lines, separately for each matrix.
Relate the intrinsic matrices to those computed in any Weyl basis. -/

noncomputable section
open ComplexConjugate
namespace Q5

lemma dimensions : Fintype.card F = 5 ∧ Fintype.card X = 25 ∧ Fintype.card Label = 24 ∧
    Fintype.card (Label ⊕ Label) = 48 := by
  have h : Fintype.card Label = 24 := by
    change Fintype.card {x : X // ¬ x = 0} = 24
    rw [Fintype.card_subtype_compl]
    simp [X,F,ZMod.card]
  exact ⟨ZMod.card _,by simp [X,F,ZMod.card],h,by rw [Fintype.card_sum,h]⟩

def line (x : Col) := Submodule.span ℂ ({x} : Set Col)
def directions (M : Table) : Set (Submodule ℂ Col) :=
  {L | ∃ i, M i ≠ 0 ∧ L = line (M i)}

lemma line_iff {x y : Col} (hy : y ≠ 0) : line y = line x ↔ ∃ k : ℂ, y=k • x := by
  constructor
  · intro he
    have h : y ∈ line x := he ▸ (Submodule.subset_span (Set.mem_singleton y) : y ∈ line y)
    obtain ⟨k,hk⟩ := Submodule.mem_span_singleton.mp h
    exact ⟨k,hk.symm⟩
  · rintro ⟨k,rfl⟩
    have hn : k ≠ 0 := fun h => hy (by rw [h,zero_smul])
    apply le_antisymm
    · exact (Submodule.span_singleton_le_iff_mem _ _).mpr
        (Submodule.mem_span_singleton.mpr ⟨k,rfl⟩)
    · exact (Submodule.span_singleton_le_iff_mem _ _).mpr
        (Submodule.mem_span_singleton.mpr ⟨k⁻¹,inv_smul_smul₀ hn x⟩)

theorem exactlyTwo_iff (M : Table) : ExactlyTwo M ↔ (directions M).ncard = 2 := by
  rw [Set.ncard_eq_two]
  constructor
  · rintro ⟨a,b,ha,hb,hn,h⟩
    refine ⟨line (M a),line (M b),fun he => ?_,?_⟩
    · obtain ⟨k,hk⟩ := (line_iff hb).mp he.symm
      exact hn k hk
    · ext L
      rw [Set.mem_insert_iff,Set.mem_singleton_iff]
      constructor
      · rintro ⟨i,hi,rfl⟩
        rcases h i with h0|he|he
        · exact (hi h0).elim
        · exact Or.inl ((line_iff hi).mpr he)
        · exact Or.inr ((line_iff hi).mpr he)
      · rintro (rfl|rfl)
        · exact ⟨a,ha,rfl⟩
        · exact ⟨b,hb,rfl⟩
  · rintro ⟨L,N,hn,h⟩
    have hl : L ∈ directions M := h.symm ▸ (by simp : L ∈ ({L,N} : Set _))
    have hr : N ∈ directions M := h.symm ▸ (by simp : N ∈ ({L,N} : Set _))
    obtain ⟨a,ha,rfl⟩ := hl
    obtain ⟨b,hb,rfl⟩ := hr
    refine ⟨a,b,ha,hb,fun k he => hn ((line_iff hb).mpr ⟨k,he⟩).symm,fun i => ?_⟩
    by_cases hi : M i = 0
    · exact Or.inl hi
    · have he : line (M i) ∈ directions M := ⟨i,hi,rfl⟩
      rw [h,Set.mem_insert_iff,Set.mem_singleton_iff] at he
      exact Or.inr (he.imp (line_iff hi).mp (line_iff hi).mp)

/-- Basis-dependent five-component formula for the original horizontal reading. -/
def horizontal (w : Col) (a : X) :=
  ∑ x, conj (w (x+a.1)) * χ (a.2*(x+(2:F)⁻¹*a.1)) * w x

namespace WeylBasis
variable {l : V} {S : Frame l} (B : WeylBasis S)

def tableG (z : State) (d : F) : Table := fun a j =>
  conj (horizontal (B.vector z j) a) * horizontal (B.vector z (j+d)) a
def tableK (z : State) (d : F) : Table := fun a j => B.tableG z (2*d) a (j+2*d)

lemma tableG_eq (z : State) (d : F) : B.tableG z d = G S z d := by
  funext a j
  rw [tableG,G,B.coeff_eq,B.coeff_eq]
  rfl

lemma tableK_eq (z : State) (d : F) : B.tableK z d = K S z d := by
  funext a j
  rw [tableK,B.tableG_eq]
  rfl
end WeylBasis

theorem model_exists (l : V) (hl : l ≠ 0) :
    Nonempty (Frame l) ∧ ∀ S : Frame l, Nonempty (WeylBasis S) :=
  ⟨frame_exists l hl,weylBasis_exists⟩

end Q5
