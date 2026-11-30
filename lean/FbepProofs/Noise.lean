/-
  Matrix identities behind Section VII and Appendix A:
  * the resolvent identity (Eq. (A5)),
  * dissipativity of the self-energy: -Im Σ = V diag(·) V† ⪰ 0 (Appendix A, step 2),
  * the Schur complement: the system block of (ω - A_r)⁻¹ is χ_r = (ω - B - Σ_r)⁻¹,
  * Proposition 4: G†ΓG = i(G - G†), unitarity of S, and ‖∂S e_p‖² = i(w†Gw - w†G†w) = -2 Im(w†Gw).
  The quantum-information facts (QFI of coherent and thermal states) are not formalized.
-/
import Mathlib

open Matrix Complex
open scoped ComplexOrder

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

namespace Fbep

variable {k n m : Type*} [Fintype k] [Fintype n] [Fintype m]
  [DecidableEq k] [DecidableEq n] [DecidableEq m]

/-! ### Resolvent identity -/

/-- χ_r - χ_∞ = χ_r (M_r - M_∞) χ_∞ for χ = (ω - M)⁻¹ (Eq. (A5) with M_r - M_∞ = Σ_r + iS). -/
theorem resolvent_identity (ω : ℂ) (M1 M0 G1 G0 : Matrix n n ℂ)
    (h1 : G1 * (ω • 1 - M1) = 1) (h0 : (ω • 1 - M0) * G0 = 1) :
    G1 - G0 = G1 * (M1 - M0) * G0 := by
  have e : M1 - M0 = (ω • 1 - M0) - (ω • 1 - M1) := by abel
  rw [e, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_assoc, h0, Matrix.mul_one, h1, Matrix.one_mul]

/-! ### Dissipativity of the self-energy -/

/-- For Σ = V diag(c) V†, the anti-Hermitian part is Im Σ = V diag(Im c) V†. -/
theorem im_part_diagonal (V : Matrix n m ℂ) (c : m → ℂ) :
    (V * diagonal c * Vᴴ - (V * diagonal c * Vᴴ)ᴴ) = (2 * I) • (V * diagonal (fun l => ((c l).im : ℂ)) * Vᴴ) := by
  have hd : (diagonal fun i => c i - star (c i)) = (2 * I) • diagonal (fun l => ((c l).im : ℂ)) := by
    rw [← diagonal_smul]; congr 1; funext l
    apply Complex.ext <;> simp <;> ring
  rw [conjTranspose_mul, conjTranspose_mul, conjTranspose_conjTranspose, diagonal_conjTranspose,
    Matrix.mul_assoc, Matrix.mul_assoc, ← Matrix.mul_sub, ← Matrix.sub_mul, diagonal_sub]
  have hstar : (star c) = fun i => star (c i) := rfl
  rw [hstar, hd, Matrix.smul_mul, Matrix.mul_smul]

/-- Im (εω + i ρ/2)⁻¹ = -(ρ/2)/((εω)² + (ρ/2)²) < 0 for ρ > 0: the Lorentzian reservoir only adds loss. -/
theorem im_inv_lorentz (a b : ℝ) (hb : 0 < b) :
    ((a + b * I)⁻¹).im = -(b / (a ^ 2 + b ^ 2)) := by
  rw [Complex.inv_im]
  simp [Complex.normSq_apply]
  ring

/-- Step 2 of the proof of Eq. (17): -Im Σ_r(ω) = V diag(b_l/(a_l² + b_l²)) V† is positive semidefinite. -/
theorem neg_im_sigma_posSemidef (V : Matrix n m ℂ) (a b : m → ℝ) (hb : ∀ l, 0 < b l) :
    (V * diagonal (fun l => (((b l / (a l ^ 2 + b l ^ 2) : ℝ)) : ℂ)) * Vᴴ).PosSemidef := by
  apply PosSemidef.mul_mul_conjTranspose_same
  rw [posSemidef_diagonal_iff]
  intro l
  have h1 : 0 ≤ b l / (a l ^ 2 + b l ^ 2) := by
    apply div_nonneg (le_of_lt (hb l)); positivity
  exact Complex.zero_le_real.mpr h1

/-! ### Schur complement: the system block of the full resolvent -/

/-- If Q = P₂₂⁻¹ and χ = (P₁₁ - P₁₂ Q P₂₁)⁻¹, then the block matrix below is a right inverse of
[[P₁₁, P₁₂], [P₂₁, P₂₂]]; in particular the top-left block of the inverse is χ. With
P₁₁ = ω - B, P₁₂ = -√r V, P₂₁ = -√r V†, P₂₂ = ω + (i/2) r P one has P₁₁ - P₁₂ Q P₂₁ = ω - B - Σ_r(ω). -/
theorem schur_right_inverse (P11 : Matrix n n ℂ) (P12 : Matrix n m ℂ) (P21 : Matrix m n ℂ)
    (P22 Q : Matrix m m ℂ) (χ : Matrix n n ℂ) (hQ : P22 * Q = 1)
    (hχ : (P11 - P12 * Q * P21) * χ = 1) :
    fromBlocks P11 P12 P21 P22
      * fromBlocks χ (-(χ * P12 * Q)) (-(Q * P21 * χ)) (Q + Q * P21 * χ * P12 * Q) = 1 := by
  rw [fromBlocks_multiply, ← fromBlocks_one]
  have hχ' : P11 * χ - P12 * Q * P21 * χ = 1 := by rw [← Matrix.sub_mul]; exact hχ
  have hQ1 : P22 * (Q * (P21 * χ)) = P21 * χ := by rw [← Matrix.mul_assoc, hQ, Matrix.one_mul]
  have hQ2 : P22 * (Q * (P21 * (χ * (P12 * Q)))) = P21 * (χ * (P12 * Q)) := by
    rw [← Matrix.mul_assoc, hQ, Matrix.one_mul]
  have hB : P11 * (χ * (P12 * Q)) - P12 * (Q * (P21 * (χ * (P12 * Q)))) = P12 * Q := by
    have := congrArg (fun Z => Z * (P12 * Q)) hχ'
    simpa only [Matrix.sub_mul, Matrix.one_mul, Matrix.mul_assoc] using this
  congr 1
  · simp only [Matrix.mul_neg, ← Matrix.mul_assoc]; rw [← sub_eq_add_neg]; exact hχ'
  · simp only [Matrix.mul_neg, Matrix.mul_add, Matrix.mul_assoc]
    linear_combination (norm := module) (-1 : ℂ) • hB
  · simp only [Matrix.mul_neg, Matrix.mul_assoc]
    rw [hQ1]; abel
  · simp only [Matrix.mul_neg, Matrix.mul_add, Matrix.mul_assoc]
    rw [hQ, hQ2]; abel

/-! ### Proposition 4: matrix identities -/

/-- For A = H - (i/2) Γ with H, Γ Hermitian and real ω, G = (ω - A)⁻¹ satisfies G†ΓG = i(G - G†). -/
theorem gamma_identity (H Γ G : Matrix k k ℂ) (ω : ℝ) (hH : Hᴴ = H) (hΓ : Γᴴ = Γ)
    (hG1 : G * ((ω : ℂ) • 1 - (H - (I / 2) • Γ)) = 1)
    (hG2 : ((ω : ℂ) • 1 - (H - (I / 2) • Γ)) * G = 1) :
    Gᴴ * Γ * G = I • (G - Gᴴ) := by
  set M := (ω : ℂ) • (1 : Matrix k k ℂ) - (H - (I / 2) • Γ) with hM
  -- M† = ω - H - (i/2) Γ, so M - M† = i Γ
  have hMh : Mᴴ = (ω : ℂ) • 1 - (H + (I / 2) • Γ) := by
    rw [hM, conjTranspose_sub, conjTranspose_smul, conjTranspose_one, conjTranspose_sub,
      conjTranspose_smul, hH, hΓ]
    simp [Complex.conj_ofReal, sub_eq_add_neg, star_div₀]
    module
  have hdiff : M - Mᴴ = I • Γ := by
    rw [hMh, hM]; module
  -- G† M† = (M G)† = 1
  have hG3 : Gᴴ * Mᴴ = 1 := by rw [← conjTranspose_mul, hG2, conjTranspose_one]
  have hΓ' : Γ = (-I) • (M - Mᴴ) := by
    rw [hdiff, smul_smul, show (-I * I) = 1 by rw [neg_mul, I_mul_I, neg_neg], one_smul]
  calc Gᴴ * Γ * G = (-I) • (Gᴴ * M * G - Gᴴ * Mᴴ * G) := by
        rw [hΓ', Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sub, Matrix.sub_mul]
    _ = (-I) • (Gᴴ - G) := by
        rw [Matrix.mul_assoc, hG2, Matrix.mul_one, hG3, Matrix.one_mul]
    _ = I • (G - Gᴴ) := by module

/-- Unitarity of S = 1 - i L† G L when Γ = L L†. -/
theorem S_unitary (H L G : Matrix k k ℂ) (ω : ℝ) (hH : Hᴴ = H)
    (hG1 : G * ((ω : ℂ) • 1 - (H - (I / 2) • (L * Lᴴ))) = 1)
    (hG2 : ((ω : ℂ) • 1 - (H - (I / 2) • (L * Lᴴ))) * G = 1) :
    (1 - I • (Lᴴ * G * L))ᴴ * (1 - I • (Lᴴ * G * L)) = 1 := by
  have hΓ : (L * Lᴴ)ᴴ = L * Lᴴ := by rw [conjTranspose_mul, conjTranspose_conjTranspose]
  have key := gamma_identity H (L * Lᴴ) G ω hH hΓ hG1 hG2
  have key' : (Lᴴ * Gᴴ * L) * (Lᴴ * G * L) = I • (Lᴴ * G * L - Lᴴ * Gᴴ * L) := by
    calc (Lᴴ * Gᴴ * L) * (Lᴴ * G * L) = Lᴴ * (Gᴴ * (L * Lᴴ) * G) * L := by
          simp only [Matrix.mul_assoc]
      _ = Lᴴ * (I • (G - Gᴴ)) * L := by rw [key]
      _ = I • (Lᴴ * G * L - Lᴴ * Gᴴ * L) := by
          simp only [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sub, Matrix.sub_mul]
  have hS : (1 - I • (Lᴴ * G * L))ᴴ = 1 + I • (Lᴴ * Gᴴ * L) := by
    rw [conjTranspose_sub, conjTranspose_one, conjTranspose_smul, conjTranspose_mul,
      conjTranspose_mul, conjTranspose_conjTranspose]
    simp only [star_def, conj_I, Matrix.mul_assoc]
    module
  have hII : I * I = (-1 : ℂ) := I_mul_I
  rw [hS]
  calc (1 + I • (Lᴴ * Gᴴ * L)) * (1 - I • (Lᴴ * G * L))
      = 1 - I • (Lᴴ * G * L) + I • (Lᴴ * Gᴴ * L) - (I * I) • ((Lᴴ * Gᴴ * L) * (Lᴴ * G * L)) := by
        simp only [Matrix.add_mul, Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one, Matrix.smul_mul,
          Matrix.mul_smul, smul_smul]
        module
    _ = 1 := by rw [key', hII]; module

/-- ‖L† G W‖² = W†G†ΓGW = i(W†GW - W†G†W); for a column W this is -2 Im(w†Gw). -/
theorem norm_sq_identity (H Γ G : Matrix k k ℂ) (L : Matrix k k ℂ) (ω : ℝ) (hH : Hᴴ = H)
    (hΓL : Γ = L * Lᴴ) (W : Matrix k Unit ℂ)
    (hG1 : G * ((ω : ℂ) • 1 - (H - (I / 2) • Γ)) = 1)
    (hG2 : ((ω : ℂ) • 1 - (H - (I / 2) • Γ)) * G = 1) :
    (Lᴴ * G * W)ᴴ * (Lᴴ * G * W) = I • (Wᴴ * G * W - Wᴴ * Gᴴ * W) := by
  have hΓ : Γᴴ = Γ := by rw [hΓL, conjTranspose_mul, conjTranspose_conjTranspose]
  have key := gamma_identity H Γ G ω hH hΓ hG1 hG2
  rw [conjTranspose_mul, conjTranspose_mul, conjTranspose_conjTranspose]
  calc Wᴴ * (Gᴴ * L) * (Lᴴ * G * W) = Wᴴ * (Gᴴ * Γ * G) * W := by
        rw [hΓL]; simp only [Matrix.mul_assoc]
    _ = Wᴴ * (I • (G - Gᴴ)) * W := by rw [key]
    _ = I • (Wᴴ * G * W - Wᴴ * Gᴴ * W) := by
        simp only [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sub, Matrix.sub_mul]

/-- The scalar step: i(a - ā) = -2 Im a. -/
theorem I_mul_sub_conj (a : ℂ) : I * (a - star a) = -2 * (a.im : ℂ) := by
  apply Complex.ext <;> simp <;> ring

end Fbep
