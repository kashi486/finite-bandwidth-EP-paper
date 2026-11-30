/-
  Appendix A "Coefficients of A_eff" and Corollary 1, for any numbers of system modes (n) and
  auxiliary modes (m).  Pure (noncommutative) matrix algebra.

  P⁻¹ is represented by a matrix `Pi` with P * Pi = 1 and Pi * P = 1.
  Moments (Eq. (4)):  S = 2 V P⁻¹ V†,  T = 4 V P⁻² V†,  U = 8 i V P⁻³ V†,  A₀ = B - i S.
-/
import Mathlib

open Matrix Complex

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

namespace Fbep

variable {n m : Type*} [Fintype n] [Fintype m] [DecidableEq n] [DecidableEq m]

/-- The Riccati equation (5), ε X (B + V X) = V† - (i/2) P X, is equivalent to the fixed-point form
X = X₀ + 2iε P⁻¹ X (B + V X) with X₀ = -2i P⁻¹ V†, whenever P is invertible. -/
theorem riccati_iff_fixed_point (B : Matrix n n ℂ) (V : Matrix n m ℂ) (P Pi : Matrix m m ℂ)
    (hPPi : P * Pi = 1) (hPiP : Pi * P = 1) (X : Matrix m n ℂ) (ε : ℂ) :
    ε • (X * (B + V * X)) = Vᴴ - (I / 2) • (P * X) ↔
      X = (-2 * I) • (Pi * Vᴴ) + (2 * I * ε) • (Pi * (X * (B + V * X))) := by
  have hII : I * I = (-1 : ℂ) := I_mul_I
  set Y := X * (B + V * X) with hY
  constructor
  · intro h
    -- multiply the Riccati equation by P⁻¹ from the left
    have h2 : ε • (Pi * Y) = Pi * Vᴴ - (I / 2) • X := by
      have := congrArg (fun Z => Pi * Z) h
      simpa [Matrix.mul_sub, Matrix.mul_smul, ← Matrix.mul_assoc, hPiP] using this
    linear_combination (norm := module) (-2 * I) • h2 + hII • X
  · intro h
    -- multiply the fixed-point form by P from the left
    have h3 : P * X = (-2 * I) • Vᴴ + (2 * I * ε) • Y := by
      have := congrArg (fun Z => P * Z) h
      simpa [Matrix.mul_add, Matrix.mul_smul, ← Matrix.mul_assoc, hPPi] using this
    linear_combination (norm := module) (I / 2) • h3 + hII • (ε • Y - Vᴴ)

/-- Appendix A: the first two coefficients of A_eff = B + V X, with X₁ = 2i P⁻¹ X₀ A₀ and
X₂ = 2i P⁻¹ (X₁ A₀ + X₀ V X₁) obtained by comparing orders in the fixed-point equation, are
V X₁ = T A₀ and V X₂ = U A₀² + T² A₀ (Eq. (6)). -/
theorem Aeff_coefficients (B : Matrix n n ℂ) (V : Matrix n m ℂ) (Pi : Matrix m m ℂ) :
    let X0 : Matrix m n ℂ := (-2 * I) • (Pi * Vᴴ)
    let A0 : Matrix n n ℂ := B + V * X0
    let T : Matrix n n ℂ := (4 : ℂ) • (V * Pi * Pi * Vᴴ)
    let U : Matrix n n ℂ := (8 * I) • (V * Pi * Pi * Pi * Vᴴ)
    let X1 : Matrix m n ℂ := (2 * I) • (Pi * X0 * A0)
    let X2 : Matrix m n ℂ := (2 * I) • (Pi * (X1 * A0 + X0 * V * X1))
    V * X1 = T * A0 ∧ V * X2 = U * A0 * A0 + T * T * A0 := by
  intro X0 A0 T U X1 X2
  have hII : I * I = (-1 : ℂ) := I_mul_I
  constructor
  · simp only [X1, X0, T, Matrix.mul_smul, Matrix.smul_mul, smul_smul, Matrix.mul_assoc]
    linear_combination (norm := module) ((-4 : ℂ) * hII) • (V * (Pi * (Pi * ((Vᴴ : Matrix m n ℂ) * A0))) : Matrix n n ℂ)
  · simp only [X2, X1, X0, T, U, Matrix.mul_smul, Matrix.smul_mul, smul_smul, Matrix.mul_add,
      Matrix.mul_assoc]
    linear_combination (norm := module)
      ((-8 * I) * hII) • (V * (Pi * (Pi * (Pi * ((Vᴴ : Matrix m n ℂ) * (A0 * A0))))) : Matrix n n ℂ)
      + ((16 * (I * I - 1)) * hII) • (V * (Pi * (Pi * ((Vᴴ : Matrix m n ℂ) * (V * (Pi * (Pi * ((Vᴴ : Matrix m n ℂ) * A0))))))) : Matrix n n ℂ)

/-- The Markovian generator: A₀ = B + V X₀ = B - i S with S = 2 V P⁻¹ V†. -/
theorem A0_eq_B_sub_iS (B : Matrix n n ℂ) (V : Matrix n m ℂ) (Pi : Matrix m m ℂ) :
    B + V * ((-2 * I) • (Pi * Vᴴ)) = B - I • ((2 : ℂ) • (V * Pi * Vᴴ)) := by
  simp only [Matrix.mul_smul, smul_smul, Matrix.mul_assoc]
  rw [sub_eq_add_neg, ← neg_smul]
  congr 2; ring

/-- Corollary 1: for a single correlation time, P⁻¹ = (1/ρ)·1, one has T = (2/ρ) S. -/
theorem corollary1 (V : Matrix n m ℂ) (ρ : ℂ) :
    let Pi : Matrix m m ℂ := ρ⁻¹ • (1 : Matrix m m ℂ)
    (4 : ℂ) • (V * Pi * Pi * Vᴴ) = (2 / ρ) • ((2 : ℂ) • (V * Pi * Vᴴ)) := by
  intro Pi
  simp only [Pi, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one, smul_smul]
  congr 1; ring

end Fbep
