/-
  Algebra behind the robustness extensions (revision 4):
  * detuned auxiliary modes: the first coefficient becomes A₁ = T A₀ - W, W = 4 V P⁻¹ Δ_a P⁻¹ V†;
  * unequal temperatures: G Γ G† = i(G - G†) and S† ∂S = -i L† G† E' G L.
-/
import FbepProofs.Noise

open Matrix Complex

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

namespace Fbep

variable {k n m : Type*} [Fintype k] [Fintype n] [Fintype m]
  [DecidableEq k] [DecidableEq n] [DecidableEq m]

/-- With a fixed auxiliary detuning Δ_a, X₁ = 2i P⁻¹ (X₀ A₀ - Δ_a X₀) and V X₁ = T A₀ - W. -/
theorem Aeff_first_coefficient_detuned (B : Matrix n n ℂ) (V : Matrix n m ℂ) (Pi Δ : Matrix m m ℂ) :
    let X0 : Matrix m n ℂ := (-2 * I) • (Pi * Vᴴ)
    let A0 : Matrix n n ℂ := B + V * X0
    let T : Matrix n n ℂ := (4 : ℂ) • (V * Pi * Pi * Vᴴ)
    let W : Matrix n n ℂ := (4 : ℂ) • (V * Pi * Δ * Pi * Vᴴ)
    let X1 : Matrix m n ℂ := (2 * I) • (Pi * (X0 * A0 - Δ * X0))
    V * X1 = T * A0 - W := by
  intro X0 A0 T W X1
  have hII : I * I = (-1 : ℂ) := I_mul_I
  simp only [X1, X0, T, W, Matrix.mul_smul, Matrix.smul_mul, smul_smul, Matrix.mul_sub,
    Matrix.mul_assoc]
  linear_combination (norm := module)
    ((-4 : ℂ) * hII) • (V * (Pi * (Pi * ((Vᴴ : Matrix m n ℂ) * A0))) : Matrix n n ℂ)
    - ((-4 : ℂ) * hII) • (V * (Pi * (Δ * (Pi * (Vᴴ : Matrix m n ℂ)))) : Matrix n n ℂ)

/-- G Γ G† = i(G - G†) (the right-handed companion of `gamma_identity`). -/
theorem gamma_identity_right (H Γ G : Matrix k k ℂ) (ω : ℝ) (hH : Hᴴ = H) (hΓ : Γᴴ = Γ)
    (hG1 : G * ((ω : ℂ) • 1 - (H - (I / 2) • Γ)) = 1)
    (hG2 : ((ω : ℂ) • 1 - (H - (I / 2) • Γ)) * G = 1) :
    G * Γ * Gᴴ = I • (G - Gᴴ) := by
  set M := (ω : ℂ) • (1 : Matrix k k ℂ) - (H - (I / 2) • Γ) with hM
  have hMh : Mᴴ = (ω : ℂ) • 1 - (H + (I / 2) • Γ) := by
    rw [hM, conjTranspose_sub, conjTranspose_smul, conjTranspose_one, conjTranspose_sub,
      conjTranspose_smul, hH, hΓ]
    simp [Complex.conj_ofReal, sub_eq_add_neg, star_div₀]
    module
  have hdiff : M - Mᴴ = I • Γ := by rw [hMh, hM]; module
  have hG4 : Mᴴ * Gᴴ = 1 := by rw [← conjTranspose_mul, hG1, conjTranspose_one]
  have hΓ' : Γ = (-I) • (M - Mᴴ) := by
    rw [hdiff, smul_smul, show (-I * I) = 1 by rw [neg_mul, I_mul_I, neg_neg], one_smul]
  calc G * Γ * Gᴴ = (-I) • (G * M * Gᴴ - G * Mᴴ * Gᴴ) := by
        rw [hΓ', Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sub, Matrix.sub_mul]
    _ = (-I) • (Gᴴ - G) := by
        rw [hG1, Matrix.one_mul, Matrix.mul_assoc, hG4, Matrix.mul_one]
    _ = I • (G - Gᴴ) := by module

/-- S† ∂S = -i L† G† E' G L for S = 1 - i L† G L and ∂S = -i L† G E' G L, when Γ = L L†. -/
theorem Sdag_dS (H L G E' : Matrix k k ℂ) (ω : ℝ) (hH : Hᴴ = H)
    (hG1 : G * ((ω : ℂ) • 1 - (H - (I / 2) • (L * Lᴴ))) = 1)
    (hG2 : ((ω : ℂ) • 1 - (H - (I / 2) • (L * Lᴴ))) * G = 1) :
    (1 - I • (Lᴴ * G * L))ᴴ * ((-I) • (Lᴴ * G * E' * G * L)) = (-I) • (Lᴴ * Gᴴ * E' * G * L) := by
  have hΓ : (L * Lᴴ)ᴴ = L * Lᴴ := by rw [conjTranspose_mul, conjTranspose_conjTranspose]
  have key := gamma_identity H (L * Lᴴ) G ω hH hΓ hG1 hG2
  have hS : (1 - I • (Lᴴ * G * L))ᴴ = 1 + I • (Lᴴ * Gᴴ * L) := by
    rw [conjTranspose_sub, conjTranspose_one, conjTranspose_smul, conjTranspose_mul,
      conjTranspose_mul, conjTranspose_conjTranspose]
    simp only [star_def, conj_I, Matrix.mul_assoc]
    module
  have key' : Lᴴ * Gᴴ * L * (Lᴴ * G * E' * G * L) = I • (Lᴴ * G * E' * G * L - Lᴴ * Gᴴ * E' * G * L) := by
    calc Lᴴ * Gᴴ * L * (Lᴴ * G * E' * G * L) = Lᴴ * (Gᴴ * (L * Lᴴ) * G) * (E' * G * L) := by
          simp only [Matrix.mul_assoc]
      _ = Lᴴ * (I • (G - Gᴴ)) * (E' * G * L) := by rw [key]
      _ = I • (Lᴴ * G * E' * G * L - Lᴴ * Gᴴ * E' * G * L) := by
          simp only [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_assoc]
  have hII : I * I = (-1 : ℂ) := I_mul_I
  rw [hS, Matrix.add_mul, Matrix.one_mul, Matrix.smul_mul, Matrix.mul_smul, key', smul_smul, smul_smul]
  linear_combination (norm := module) ((-I) * hII) • (Lᴴ * G * E' * G * L - Lᴴ * Gᴴ * E' * G * L)

end Fbep
