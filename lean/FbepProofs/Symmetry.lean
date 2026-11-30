/-
  Proposition 2, step 1: the anti-PT symmetry G A_r G⁻¹ = -conj(A_r), as block-matrix algebra.

  A_r = [[B, √r V], [√r V†, -(i/2) r P]],  G = diag(Γ_s, Γ_a) with Γ_s² = 1 and Γ_a² = 1 (so G⁻¹ = G).
  Γ_s and Γ_a are real diagonal sign matrices; here we only use that they are Hermitian
  (Γ† = Γ), that P is real, and that Γ_a P Γ_a = P.
  conj(M) denotes the entrywise complex conjugate `M.map star`.
-/
import Mathlib

open Matrix Complex

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

namespace Fbep

variable {n m : Type*} [Fintype n] [Fintype m] [DecidableEq n] [DecidableEq m]

/-- The full generator of Eq. (1). -/
noncomputable def Ar (B : Matrix n n ℂ) (V : Matrix n m ℂ) (P : Matrix m m ℂ) (r : ℝ) :
    Matrix (n ⊕ m) (n ⊕ m) ℂ :=
  fromBlocks B ((Real.sqrt r : ℂ) • V) ((Real.sqrt r : ℂ) • Vᴴ) ((-(I / 2) * r) • P)

omit [Fintype n] [Fintype m] [DecidableEq n] [DecidableEq m] in
theorem map_star_smul {a b : Type*} (c : ℂ) (M : Matrix a b ℂ) :
    (c • M).map star = star c • M.map star := by
  ext i j; simp [mul_comm]

/-- The lower-left block relation is the conjugate transpose of the upper-right one. -/
theorem lower_block (V : Matrix n m ℂ) (Γs : Matrix n n ℂ) (Γa : Matrix m m ℂ)
    (hsH : Γsᴴ = Γs) (haH : Γaᴴ = Γa) (hV : Γs * V.map star * Γa = -V) :
    Γa * (Vᴴ).map star * Γs = -Vᴴ := by
  have h := congrArg conjTranspose hV
  rw [conjTranspose_mul, conjTranspose_mul, hsH, haH, conjTranspose_neg] at h
  have e : (V.map star)ᴴ = (Vᴴ).map star := by ext i j; simp [conjTranspose_apply]
  rw [e, ← Matrix.mul_assoc] at h
  exact h

theorem antiPT_symmetry (B : Matrix n n ℂ) (V : Matrix n m ℂ) (P : Matrix m m ℂ) (r : ℝ)
    (Γs : Matrix n n ℂ) (Γa : Matrix m m ℂ) (hsH : Γsᴴ = Γs) (haH : Γaᴴ = Γa)
    (hB : Γs * B.map star * Γs = -B) (hV : Γs * V.map star * Γa = -V)
    (hP_real : P.map star = P) (hP : Γa * P * Γa = P) :
    fromBlocks Γs 0 0 Γa * (Ar B V P r).map star * fromBlocks Γs 0 0 Γa = -(Ar B V P r) := by
  have hVt := lower_block V Γs Γa hsH haH hV
  have hsqrt : star ((Real.sqrt r : ℂ)) = (Real.sqrt r : ℂ) := by simp
  have hcoef : star (-(I / 2) * (r : ℂ)) = -(-(I / 2) * (r : ℂ)) := by
    simp [star_div₀]; ring
  rw [Ar, fromBlocks_map, fromBlocks_multiply, fromBlocks_multiply, fromBlocks_neg]
  simp only [Matrix.zero_mul, Matrix.mul_zero, add_zero, zero_add, map_star_smul, hsqrt, hcoef,
    hP_real, Matrix.mul_smul, Matrix.smul_mul, smul_zero]
  congr 1
  all_goals first
    | exact hB
    | (rw [hV, smul_neg])
    | (rw [hVt, smul_neg])
    | (rw [hP, neg_smul])

end Fbep
