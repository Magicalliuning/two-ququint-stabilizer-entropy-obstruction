import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Data.ZMod.Basic

/-! B-Q5-L2. A row is kept in its eigenspace in the original space.
The same transverse Weyl action therefore computes its matrix coefficients
in every choice of orthonormal coordinates on the row. -/
noncomputable section
open ComplexConjugate
namespace Q5
abbrev F := ZMod 5
abbrev X := F × F
abbrev V := X × X
abbrev State := X → ℂ
abbrev Label := {a : X // a ≠ 0}
abbrev Col := F → ℂ
abbrev Table := Label → Col

def ζ : ℂ := Complex.exp (2 * Real.pi * Complex.I / 5)
def χ (t : F) : ℂ := ζ ^ t.val
def dot (v x : X) : F := v.1*x.1 + v.2*x.2
def symp (b c : V) : F := dot b.2 c.1 - dot b.1 c.2

/-- The input ket at x contributes to x+u with phase χ(v·(x+u/2)). -/
def W (b : V) (z : State) : State :=
  fun y => χ (dot b.2 (y - (2 : F)⁻¹ • b.1)) * z (y - b.1)
def ip (z w : State) : ℂ := ∑ x, conj (z x) * w x
def UnitState (z : State) : Prop := ip z z = 1
def Flat (z : State) : Prop :=
  ∀ b : V, b ≠ 0 → Complex.normSq (ip z (W b z)) = 1 / 26

def vertical : V := ((0, 0), (0, 1))
def transverse (a : X) : V := ((a.1, 0), (a.2, 0))

/-- Any symplectic coordinate system carrying vertical modulation to l. -/
structure Frame (l : V) where
  e : V ≃ₗ[F] V
  form : ∀ b c, symp (e b) (e c) = symp b c
  axis : e vertical = l

/-- Spectral projection onto eigenvalue ζʲ for the vertical displacement. -/
def row (l : V) (z : State) (j : F) : State :=
  fun x => (∑ t : F, χ (-(j*t)) * W (t • l) z x) / 5

variable {l : V}
def A (S : Frame l) (z : State) (a : X) (j : F) : ℂ :=
  ip (row l z j) (W (S.e (transverse a)) (row l z j))
def G (S : Frame l) (z : State) (d : F) : Table :=
  fun a j => conj (A S z a j) * A S z a (j+d)
def K (S : Frame l) (z : State) (d : F) : Table :=
  fun a j => G S z (2*d) a (j+2*d)

/-- Two represented lines with distinct directions, covering all nonzero
columns. Multipliers for a nonzero column are necessarily nonzero. -/
def ExactlyTwo (M : Table) : Prop :=
  ∃ a b, M a ≠ 0 ∧ M b ≠ 0 ∧ (∀ k : ℂ, M b ≠ k • M a) ∧
    ∀ c, M c = 0 ∨ (∃ k : ℂ, M c = k • M a) ∨ ∃ k : ℂ, M c = k • M b

def join (P Q : Table) : Matrix F (Label ⊕ Label) ℂ :=
  Matrix.of fun j a => Sum.elim P Q a j

def Target : Prop :=
  ∀ (z : State), UnitState z → Flat z →
  ∀ (l : V), l ≠ 0 → ∀ (S : Frame l) (d : F), d ≠ 0 →
  ExactlyTwo (G S z d) → ExactlyTwo (K S z d) →
  3 ≤ (join (G S z d) (K S z d)).rank

end Q5
