import WeylBasis

/-! Recover the ordinary five-component rows and their horizontal matrix
coefficients from the intrinsic spectral projections in Statement. -/

noncomputable section
open ComplexConjugate
namespace Q5

lemma ip_sum {ι : Type} [Fintype ι] (z : State) (v : ι → State) (c : ι → ℂ) :
    ip z (∑ i, c i • v i) = ∑ i, c i * ip z (v i) := by
  simp only [ip,Finset.sum_apply,Pi.smul_apply,smul_eq_mul,Finset.mul_sum]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun x _ => by ring

lemma W_sum {ι : Type} [Fintype ι] (b : V) (v : ι → State) (c : ι → ℂ) :
    W b (∑ i, c i • v i) = ∑ i, c i • W b (v i) := by
  funext x
  simp only [W,Finset.sum_apply,Pi.smul_apply,smul_eq_mul,Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by ring

namespace WeylBasis
variable {l : V} {S : Frame l} (B : WeylBasis S)
lemma recover (c : X → ℂ) (x : X) :
    ip (B.ket x) (∑ i, c i • B.ket i) = c x := by
  rw [ip_sum]
  simp [B.orth]

lemma independent : LinearIndependent ℂ B.ket := by
  rw [Fintype.linearIndependent_iff]
  intro c h x
  rw [← B.recover c x,h]
  simp [ip]

lemma expansion (z : State) : (∑ i, ip (B.ket i) z • B.ket i) = z := by
  have hs : z ∈ Submodule.span ℂ (Set.range B.ket) := by
    rw [B.independent.span_eq_top_of_card_eq_finrank (Module.finrank_pi ℂ).symm]
    exact Submodule.mem_top
  obtain ⟨c,hc⟩ := (Submodule.mem_span_range_iff_exists_fun ℂ).mp hs
  rw [← hc]
  simp only [B.recover]

lemma vertical_eigen (x : X) : Eigen l x.2 (B.ket x) := by
  have h := B.action vertical x
  rw [S.axis] at h
  simpa [Eigen,vertical,dot,show (0,0) = (0:X) by rfl] using h

lemma projected (z : State) (j : F) (x : X) :
    ip (B.ket x) (row l z j) = if x.2=j then ip (B.ket x) z else 0 := by
  split_ifs with he
  · rw [← he]
    have h := congrArg (starRingEnd ℂ) (row_inner z (B.vertical_eigen x))
    simp only [ip_conj] at h
    exact h.symm
  · exact eigen_orth (B.vertical_eigen x) (eigen_row _ _ _) he

/-- The actual five-component row in any compatible Weyl basis. -/
def vector (z : State) (j : F) : Col := fun x => ip (B.ket (x,j)) z

lemma row_eq (z : State) (j : F) :
    row l z j = ∑ i, B.vector z j i • B.ket (i,j) := by
  have h := B.expansion (row l z j)
  rw [Fintype.sum_prod_type] at h
  simp only [B.projected,ite_smul,zero_smul,Finset.sum_ite_eq',Finset.mem_univ,if_true] at h
  exact h.symm

lemma coeff_eq (z : State) (j : F) (a : X) :
    A S z a j = ∑ x, conj (B.vector z j (x+a.1)) *
      χ (a.2*(x+(2:F)⁻¹*a.1)) * B.vector z j x := by
  unfold A
  conv_lhs => arg 2; arg 2; rw [B.row_eq]
  rw [W_sum,ip_sum]
  apply Finset.sum_congr rfl
  intro x _
  rw [B.action]
  have he (b : ℂ) (w : State) :
      ip (row l z j) (fun i => b*w i) = b*conj (ip w (row l z j)) := by
    rw [ip_conj]
    unfold ip
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [he,B.projected]
  simp [vector,transverse,dot,Prod.mk_add_mk,Prod.smul_mk]
  ring

end WeylBasis

end Q5
