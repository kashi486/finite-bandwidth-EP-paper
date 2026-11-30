/-
  The four estimates behind the uniform response bound, Eq. (17) and Appendix A:
  * Step 1: |εω + iρ/2| ≥ ρ/2;
  * Step 2: numerical-range bound — if -Im⟪x, Mx⟫ ≥ d‖x‖² for all x, then ‖(ω - M)x‖ ≥ d‖x‖
    for real ω, hence ‖(ω - M)⁻¹‖ ≤ 1/d;
  * Step 3: if ‖Mx‖ ≤ R‖x‖, then ‖(ω - M)x‖ ≥ (|ω| - R)‖x‖;
  * Step 4: the maximum of |ω| b(ω)² is (R + d)/d², with b = 1/d for |ω| ≤ R + d and 1/(|ω| - R) beyond.
  Steps 2 and 3 are stated for a linear map on any complex inner-product space (in particular on ℂⁿ).
  Combining them with the resolvent identity (FbepProofs.Noise) and submultiplicativity of the
  operator norm gives Eq. (17); that assembly is not written out here.
-/
import Mathlib

open Complex

set_option linter.unusedSimpArgs false

namespace Fbep

/-- Step 1. -/
theorem lorentz_denominator_bound (x ρ : ℝ) (hρ : 0 ≤ ρ) :
    ρ / 2 ≤ ‖((x : ℂ) + ((ρ / 2 : ℝ) : ℂ) * I)‖ := by
  have h := Complex.abs_im_le_norm ((x : ℂ) + ((ρ / 2 : ℝ) : ℂ) * I)
  simp at h
  rw [abs_of_nonneg (by linarith)] at h
  push_cast at h ⊢
  linarith

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- Step 2 (numerical range): a uniform lower bound on -Im⟪x, Mx⟫ bounds ‖(ω - M)x‖ from below. -/
theorem numerical_range_bound (M : E →ₗ[ℂ] E) (d ω : ℝ)
    (hd : ∀ x : E, d * ‖x‖ ^ 2 ≤ -(inner ℂ x (M x)).im) (x : E) :
    d * ‖x‖ ≤ ‖(ω : ℂ) • x - M x‖ := by
  rcases eq_or_ne x 0 with rfl | hx
  · simp
  have hxpos : 0 < ‖x‖ := norm_pos_iff.mpr hx
  -- Im⟪x, ωx - Mx⟫ = -Im⟪x, Mx⟫ because ⟪x, ωx⟫ = ω‖x‖² is real
  have him : (inner ℂ x ((ω : ℂ) • x - M x)).im = -(inner ℂ x (M x)).im := by
    have h0 : (inner ℂ x x).im = 0 := by
      have := inner_self_im (𝕜 := ℂ) x
      simpa using this
    rw [inner_sub_right, inner_smul_right, Complex.sub_im, Complex.mul_im, h0]
    simp
  have hle : -(inner ℂ x (M x)).im ≤ ‖x‖ * ‖(ω : ℂ) • x - M x‖ := by
    rw [← him]
    calc (inner ℂ x ((ω : ℂ) • x - M x)).im ≤ ‖inner ℂ x ((ω : ℂ) • x - M x)‖ :=
          (le_abs_self _).trans (Complex.abs_im_le_norm _)
      _ ≤ ‖x‖ * ‖(ω : ℂ) • x - M x‖ := norm_inner_le_norm _ _
  have := (hd x).trans hle
  have h2 : d * ‖x‖ * ‖x‖ ≤ ‖(ω : ℂ) • x - M x‖ * ‖x‖ := by nlinarith
  exact le_of_mul_le_mul_right h2 hxpos

/-- Consequence of Step 2: ‖(ω - M)⁻¹ y‖ ≤ ‖y‖/d. -/
theorem resolvent_norm_bound (M : E →ₗ[ℂ] E) (d ω : ℝ) (hdpos : 0 < d)
    (hd : ∀ x : E, d * ‖x‖ ^ 2 ≤ -(inner ℂ x (M x)).im) (y x : E)
    (hxy : (ω : ℂ) • x - M x = y) : ‖x‖ ≤ ‖y‖ / d := by
  have := numerical_range_bound M d ω hd x
  rw [hxy] at this
  rw [le_div_iff₀ hdpos]; linarith

/-- Step 3 (large frequency). -/
theorem large_freq_bound (M : E →ₗ[ℂ] E) (R : ℝ) (ω : ℂ) (hR : ∀ x : E, ‖M x‖ ≤ R * ‖x‖) (x : E) :
    (‖ω‖ - R) * ‖x‖ ≤ ‖ω • x - M x‖ := by
  have h1 : ‖ω • x‖ ≤ ‖ω • x - M x‖ + ‖M x‖ := by
    calc ‖ω • x‖ = ‖(ω • x - M x) + M x‖ := by rw [sub_add_cancel]
      _ ≤ ‖ω • x - M x‖ + ‖M x‖ := norm_add_le _ _
  rw [norm_smul] at h1
  nlinarith [hR x]

/-- Step 4: maximization of |ω| b(ω)². -/
theorem max_bound (R d w : ℝ) (hR : 0 ≤ R) (hd : 0 < d) (_hw : 0 ≤ w) :
    (w ≤ R + d → w * (1 / d) ^ 2 ≤ (R + d) / d ^ 2) ∧
    (R + d < w → w * (1 / (w - R)) ^ 2 ≤ (R + d) / d ^ 2) := by
  constructor
  · intro h
    rw [div_pow, one_pow, mul_one_div]
    exact div_le_div_of_nonneg_right h (by positivity)
  · intro h
    have hwR : 0 < w - R := by linarith
    rw [div_pow, one_pow, mul_one_div, div_le_div_iff₀ (by positivity) (by positivity)]
    -- (R+d)(w-R)² - w d² = (R+d) t² + t d (2R + d) with t = w - R - d ≥ 0
    nlinarith [mul_nonneg (mul_nonneg (le_of_lt hd) (by linarith : (0:ℝ) ≤ w - R - d))
      (by linarith : (0:ℝ) ≤ 2 * R + d), mul_nonneg (by linarith : (0:ℝ) ≤ R + d)
      (sq_nonneg (w - R - d))]

end Fbep
