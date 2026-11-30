/-
  Proposition 2, steps 2–4.
  Step 1 (FbepProofs.Symmetry) gives G A G⁻¹ = -conj(A) with G² = 1.  Here:
  * the spectrum is symmetric: det(z - A) = 0 ⇔ det(-z̄ - A) = 0;
  * a fixed point of z ↦ -z̄ (the EP eigenvalue z₀) is purely imaginary;
  * if the slow pair {z₊, z₋} is mapped onto itself, then Δ = (z₊ - z₋)² is real, with
    Δ ≤ 0 when each pole is fixed and Δ ≥ 0 when the two are exchanged.
  (That the map sends the slow pair to itself, i.e. that no other eigenvalue lies in the small
  invariant disk around z₀, uses continuity of eigenvalues and is not formalized.)
-/
import Mathlib

open Matrix Complex

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

namespace Fbep

variable {k : Type*} [Fintype k] [DecidableEq k]

/-- det(conj M) = conj(det M). -/
theorem det_map_star (M : Matrix k k ℂ) : det (M.map star) = star (det M) := by
  have := RingHom.map_det (starRingEnd ℂ) M
  simpa [RingHom.mapMatrix_apply] using this.symm

/-- Step 1 ⇒ spectral symmetry: det(-z̄ - A) = (-1)^|k| · conj det(z - A). -/
theorem det_reflected (A G : Matrix k k ℂ) (hGG : G * G = 1) (hsym : G * A.map star * G = -A)
    (z : ℂ) :
    det ((-star z) • (1 : Matrix k k ℂ) - A) = (-1) ^ Fintype.card k * star (det (z • 1 - A)) := by
  have hdetG : det G * det G = 1 := by rw [← det_mul, hGG, det_one]
  -- -z̄ - A = G (-(conj(z - A))) G
  have e : (-star z) • (1 : Matrix k k ℂ) - A = G * (-(z • (1 : Matrix k k ℂ) - A).map star) * G := by
    have h1 : (z • (1 : Matrix k k ℂ) - A).map star = (star z) • (1 : Matrix k k ℂ) - A.map star := by
      ext i j; by_cases h : i = j <;> simp [h, Matrix.one_apply]
    rw [h1, Matrix.mul_neg, Matrix.neg_mul, Matrix.mul_sub, Matrix.sub_mul,
      Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one, hGG, hsym]
    module
  rw [e, det_mul, det_mul, det_neg, det_map_star]
  linear_combination ((-1) ^ Fintype.card k * star (det (z • 1 - A))) * hdetG

/-- Hence z is an eigenvalue iff -z̄ is. -/
theorem eigen_reflect (A G : Matrix k k ℂ) (hGG : G * G = 1) (hsym : G * A.map star * G = -A)
    (z : ℂ) (hz : det (z • (1 : Matrix k k ℂ) - A) = 0) :
    det ((-star z) • (1 : Matrix k k ℂ) - A) = 0 := by
  rw [det_reflected A G hGG hsym z, hz, star_zero, mul_zero]

/-- Step 2: a fixed point of z ↦ -z̄ is purely imaginary. -/
theorem fixed_point_imag (z : ℂ) (h : z = -star z) : z.re = 0 := by
  have := congrArg Complex.re h
  simp at this
  linarith

/-- Steps 3–4: if the pair {z₊, z₋} is mapped onto itself by z ↦ -z̄, then Δ = (z₊ - z₋)² is real;
Δ ≤ 0 if each pole is fixed, Δ ≥ 0 if the two are exchanged. -/
theorem delta_real (zp zm : ℂ) :
    ((zp = -star zp ∧ zm = -star zm) → ((zp - zm) ^ 2).im = 0 ∧ ((zp - zm) ^ 2).re ≤ 0) ∧
    ((zp = -star zm ∧ zm = -star zp) → ((zp - zm) ^ 2).im = 0 ∧ 0 ≤ ((zp - zm) ^ 2).re) := by
  constructor
  · rintro ⟨h1, h2⟩
    have r1 := fixed_point_imag zp h1
    have r2 := fixed_point_imag zm h2
    refine ⟨?_, ?_⟩
    · simp [pow_two, r1, r2]
    · simp [pow_two, r1, r2]; nlinarith [sq_nonneg (zp.im - zm.im)]
  · rintro ⟨h1, h2⟩
    have hre := congrArg Complex.re h1
    have him := congrArg Complex.im h1
    simp at hre him
    refine ⟨?_, ?_⟩
    · simp [pow_two]; rw [him]; ring
    · simp [pow_two]; rw [him]; nlinarith [sq_nonneg (zp.re - zm.re)]

end Fbep
