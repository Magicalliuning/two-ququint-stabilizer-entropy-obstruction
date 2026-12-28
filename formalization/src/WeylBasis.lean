import RowParseval
import FrameExistence

/-! Averaging over the modulation subgroup has nonzero trace. Normalize one
nonzero image and translate it to obtain an orthonormal coordinate system
for the specified symplectic frame. -/

noncomputable section
open ComplexConjugate
namespace Q5

def point (x y : X) : ℂ := if y=x then 1 else 0

lemma W_diagonal (b : V) :
    ∑ x, W b (point x) x = if b=0 then 25 else 0 := by
  obtain ⟨u,v⟩ := b
  by_cases h : u=0
  · subst u
    simp only [W,point,smul_zero,sub_zero,if_true,mul_one]
    simp_rw [dot_symm v]
    simp [sum_X]
  · simp [W,point,sub_eq_self,h]

variable {l : V}
def seed (S : Frame l) (x y : X) := ∑ v : X, W (S.e (0,v)) (point x) y
def Invariant (S : Frame l) (w : State) := ∀ v, W (S.e (0,v)) w = w

lemma seed_nonzero (S : Frame l) : ∃ x, seed S x x ≠ 0 := by
  by_contra! h
  have hs : ∑ x, seed S x x = 0 := by simp [h]
  unfold seed at hs
  rw [Finset.sum_comm] at hs
  simp_rw [W_diagonal] at hs
  have he (v : X) : S.e (0,v) = 0 ↔ v = 0 := by simp
  simp [he] at hs

lemma seed_fixed (S : Frame l) (x : X) : Invariant S (seed S x) := by
  intro v
  funext y
  have h (u : X) : W (S.e (0,v)) (W (S.e (0,u)) (point x)) = W (S.e (0,v+u)) (point x) := by
    rw [W_ortho _ _ (by rw [S.form];simp [symp,dot]),← map_add]
    simp [Prod.mk_add_mk]
  unfold seed
  rw [← Equiv.sum_comp (Equiv.addLeft v) (fun u => W (S.e (0,u)) (point x) y)]
  simp only [Equiv.coe_addLeft,← h]
  simp only [W,Finset.mul_sum]

lemma unit_invariant (S : Frame l) : ∃ w, UnitState w ∧ Invariant S w := by
  obtain ⟨x,hx⟩ := seed_nonzero S
  let w := seed S x
  let p := ∑ y, Complex.normSq (w y)
  have hp : 0 < p := Finset.sum_pos' (fun _ _ => Complex.normSq_nonneg _)
    ⟨x,Finset.mem_univ _,Complex.normSq_pos.mpr hx⟩
  have hn : ip w w = (p : ℂ) := by
    simp only [p,ip,Complex.ofReal_sum,Complex.normSq_eq_conj_mul_self]
  let a : ℂ := (↑(Real.sqrt p) : ℂ)⁻¹
  refine ⟨fun y => a*w y,?_,?_⟩
  · unfold UnitState
    rw [ip_scalar,hn]
    have hs : (↑(Real.sqrt p):ℂ)^2 = (p:ℂ) := by exact_mod_cast Real.sq_sqrt hp.le
    have hp' : (p:ℂ) ≠ 0 := by exact_mod_cast hp.ne'
    dsimp only [a]
    rw [map_inv₀,Complex.conj_ofReal,← pow_two,inv_pow,hs,inv_mul_cancel₀ hp']
  · intro v
    funext y
    rw [W_scalar,show W (S.e (0,v)) w = w from seed_fixed S x v]

/-- An actual orthonormal Weyl basis with the specified label coordinates. -/
structure WeylBasis (S : Frame l) where
  ket : X → State
  orth : ∀ x y, ip (ket x) (ket y) = if x=y then 1 else 0
  action : ∀ b x, W (S.e b) (ket x) =
    fun y => χ (dot b.2 (x+(2:F)⁻¹ • b.1)) * ket (x+b.1) y

variable {S : Frame l}
def orbit (S : Frame l) (w : State) (x : X) := W (S.e (x,0)) w

lemma orbit_phase {w : State} (hw : Invariant S w) (u v y : X) :
    W (S.e (u,v)) w y = χ (dot v u / 2) * orbit S w u y := by
  have h := W_comp (S.e (u,0)) (S.e (0,v)) w y
  rw [hw v,S.form,← map_add] at h
  simp only [Prod.mk_add_mk,zero_add,add_zero,symp,show dot 0 0=0 by simp [dot],
    zero_sub,dot_symm u v,neg_div] at h
  rw [orbit,h,← mul_assoc,← chi_add,add_neg_cancel,chi_zero,one_mul]

lemma orbit_action {w : State} (hw : Invariant S w) (b : V) (x : X) :
    W (S.e b) (orbit S w x) = fun y =>
      χ (dot b.2 (x+(2:F)⁻¹ • b.1)) * orbit S w (x+b.1) y := by
  funext y
  obtain ⟨u,v⟩ := b
  unfold orbit
  rw [W_comp,S.form,← map_add]
  simp only [Prod.mk_add_mk,add_zero,add_comm u x]
  rw [orbit_phase hw,← mul_assoc,← chi_add]
  unfold orbit
  congr 2
  simp only [symp,dot,Prod.fst_add,Prod.snd_add,Prod.smul_fst,Prod.smul_snd,smul_eq_mul,
    Prod.fst_zero,Prod.snd_zero]
  field_simp [two_ne]
  ring

lemma dot_separates {x y : X} (h : x ≠ y) : ∃ v, dot v x ≠ dot v y := by
  by_contra! hn
  exact h (Prod.ext (by simpa [dot] using hn (1,0)) (by simpa [dot] using hn (0,1)))

theorem weylBasis_exists (S : Frame l) : Nonempty (WeylBasis S) := by
  obtain ⟨w,hu,hw⟩ := unit_invariant S
  have he (x v : X) : Eigen (S.e (0,v)) (dot v x) (orbit S w x) := by
    unfold Eigen
    rw [orbit_action hw]
    simp
  refine ⟨orbit S w,?_,orbit_action hw⟩
  intro x y
  split_ifs with h
  · subst y
    unfold orbit
    rw [ip_W]
    exact hu
  · obtain ⟨v,hv⟩ := dot_separates h
    exact eigen_orth (he x v) (he y v) hv

end Q5
