/-
  Exact values quoted in the paper for the examples E1 and E3, for the counterexample after
  Corollary 1, and for the first-order EP restoration of E1.  All are finite computations with
  explicit 2×2 complex matrices, checked by Lean's kernel.
-/
import FbepProofs.TwoByTwo

open Matrix Complex

set_option linter.unusedSimpArgs false

/-- Close an equation between explicit complex expressions involving `I`. -/
macro "cplx_close" : tactic =>
  `(tactic| ((try ring_nf) <;> (try simp [Complex.I_sq, Complex.I_pow_four]) <;> (try ring_nf) <;>
      (try simp [Complex.I_sq]) <;> (try ring)))

namespace Fbep

/-- A tactic-free helper: split a complex equation into real and imaginary parts. -/
theorem ext_re_im {a b : ℂ} (h1 : a.re = b.re) (h2 : a.im = b.im) : a = b := Complex.ext h1 h2

/-! ### E1 (common pseudomode) at d = -1, η = 1 -/

/-- E1: z₀ = -5i/2. -/
noncomputable def z0E1 : ℂ := -(5 / 2) * I

/-- E1: A₀ = B - iS with B from Eq. (3) at d = -1, η = 1 and S = (1/2) u u†. -/
noncomputable def A0E1 : M2 := !![-(1/2) - (7/2) * I, 1 - (1/2) * I; 1 - (1/2) * I, (1/2) - (3/2) * I]

/-- E1: nilpotent part N = A₀ - z₀. -/
noncomputable def NE1 : M2 := A0E1 - z0E1 • (1 : M2)

/-- E1: T = u u†, U = 2i u u†. -/
noncomputable def TE1 : M2 := !![1, 1; 1, 1]
noncomputable def UE1 : M2 := !![2 * I, 2 * I; 2 * I, 2 * I]

theorem E1_N_entries : NE1 = !![-(1/2) - I, 1 - (1/2) * I; 1 - (1/2) * I, (1/2) + I] := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [NE1, A0E1, z0E1] <;> cplx_close

theorem E1_is_EP : NE1 * NE1 = 0 ∧ trace NE1 = 0 ∧ NE1 ≠ 0 := by
  rw [E1_N_entries]
  refine ⟨?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [mul_apply, Fin.sum_univ_two] <;> cplx_close
  · simp [trace_fin_two] <;> cplx_close
  · intro h
    have := congrFun (congrFun h 0) 1
    simp at this
    have := congrArg Complex.re this
    simp at this

/-- E1: 4κ₁ = 4 z₀ tr(NT) = -10 - 20i. -/
theorem E1_kappa1 : 4 * (z0E1 * trace (NE1 * TE1)) = -10 - 20 * I := by
  rw [E1_N_entries]
  simp [z0E1, TE1, trace_fin_two, mul_apply, Fin.sum_univ_two]
  cplx_close

/-- E1: Δ₂ = 4 · D2quarter = -102 - 164 i. -/
theorem E1_Delta2 : 4 * D2quarter z0E1 NE1 TE1 UE1 = -102 - 164 * I := by
  rw [E1_N_entries]
  simp [D2quarter, q, z0E1, TE1, UE1, trace_fin_two, det_fin_two, mul_apply, Fin.sum_univ_two]
  cplx_close

/-- E1: A₀ = B - iS with B from Eq. (3) at (d, η) = (-1, 1), S = 2 V P⁻¹ V† = (1/2) u u†,
and T = 4 V P⁻² V† = u u†, U = 8i V P⁻³ V† = 2i u u† for V = u/2, P = 1. -/
theorem E1_from_model :
    let V : Matrix (Fin 2) (Fin 1) ℂ := !![1/2; 1/2]
    let B : M2 := !![(-1)/2 - (2 + 1) * I, 1; 1, -((-1)/2) - (2 - 1) * I]
    A0E1 = B - I • ((2 : ℂ) • (V * Vᴴ)) ∧ TE1 = (4 : ℂ) • (V * Vᴴ) ∧ UE1 = (8 * I) • (V * Vᴴ) := by
  intro V B
  refine ⟨?_, ?_, ?_⟩ <;>
    (ext i j; fin_cases i <;> fin_cases j <;>
      simp [A0E1, TE1, UE1, V, B, mul_apply, conjTranspose_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_one] <;> cplx_close)

/-! ### E3 (zero contraction) -/

noncomputable def z0E3 : ℂ := -(5 / 2) * I
noncomputable def NE3 : M2 := !![-I, 1; 1, I]
noncomputable def TE3 : M2 := !![3/4, -(1/4) * I; (1/4) * I, 3/4]
noncomputable def UE3 : M2 := !![(5/4) * I, 3/4; -(3/4), (5/4) * I]

/-- E3: projectors onto v± = (1, ±i)/√2, and S = 2 Σ c_ℓ ρ_ℓ⁻¹ P_ℓ = 1/2, T = Σ ρ_ℓ⁻¹ P_ℓ,
U = 2i Σ ρ_ℓ⁻² P_ℓ for c_ℓ = ρ_ℓ/4, ρ = (1, 2). -/
theorem E3_from_model :
    let Pp : M2 := !![1/2, -(1/2) * I; (1/2) * I, 1/2]
    let Pm : M2 := !![1/2, (1/2) * I; -(1/2) * I, 1/2]
    (Pp + Pm = 1) ∧ ((2 : ℂ) • ((1/4 : ℂ) • Pp + (1/4 : ℂ) • Pm) = (1/2 : ℂ) • (1 : M2)) ∧
      TE3 = Pp + (1/2 : ℂ) • Pm ∧ UE3 = (2 * I) • (Pp + (1/4 : ℂ) • Pm) ∧
      NE3 = !![0, 1; 1, 0] - I • !![(7/2 : ℂ), 0; 0, 3/2] - z0E3 • (1 : M2) := by
  intro Pp Pm
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;>
    (ext i j; fin_cases i <;> fin_cases j <;>
      simp [Pp, Pm, TE3, UE3, NE3, z0E3, Matrix.one_apply] <;> cplx_close)

theorem E3_kappa1_zero : trace (NE3 * TE3) = 0 := by
  simp [NE3, TE3, trace_fin_two, mul_apply, Fin.sum_univ_two] <;> cplx_close

theorem E3_trNU_zero : trace (NE3 * UE3) = 0 := by
  simp [NE3, UE3, trace_fin_two, mul_apply, Fin.sum_univ_two] <;> cplx_close

/-- E3: Δ₂ = -25/16, hence r|z₊ - z₋| → 5/4. -/
theorem E3_Delta2 : 4 * D2quarter z0E3 NE3 TE3 UE3 = -(25 / 16) := by
  have h1 := E3_kappa1_zero
  have h2 := E3_trNU_zero
  rw [(D2_zero_contraction z0E3 NE3 TE3 UE3 (by simp [NE3, trace_fin_two]) h1).1, h2]
  simp [q, z0E3, TE3, trace_fin_two, det_fin_two]
  cplx_close

/-! ### Counterexample after Corollary 1: same A₀, different κ₁ -/

noncomputable def sx : M2 := !![0, 1; 1, 0]

/-- Both splittings give A₀ = σ_x - i diag(3.5, 1.5). -/
theorem same_A0 :
    (sx - I • !![(3 : ℂ), 0; 0, 1]) - I • !![(1/2 : ℂ), 0; 0, 1/2]
      = (sx - I • !![(11/4 : ℂ), 0; 0, 5/4]) - I • !![(3/4 : ℂ), 0; 0, 1/4] := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [sx] <;> cplx_close

/-- κ₁ = z₀ tr(N T) with T = 2S (ρ = 1): zero for S = 1/2, -5/2 for S = diag(0.75, 0.25). -/
theorem counterexample_kappa1 :
    z0E3 * trace (NE3 * ((2 : ℂ) • !![(1/2 : ℂ), 0; 0, 1/2])) = 0 ∧
    z0E3 * trace (NE3 * ((2 : ℂ) • !![(3/4 : ℂ), 0; 0, 1/4])) = -(5 / 2) := by
  constructor
  · simp [z0E3, NE3, trace_fin_two, mul_apply, Fin.sum_univ_two] <;> cplx_close
  · simp [z0E3, NE3, trace_fin_two, mul_apply, Fin.sum_univ_two] <;> cplx_close

/-- The two splittings are both passive and give the same Markovian EP structure: A₀ - z₀ = N_{E3}. -/
theorem counterexample_same_N :
    (sx - I • !![(3 : ℂ), 0; 0, 1]) - I • !![(1/2 : ℂ), 0; 0, 1/2] - z0E3 • (1 : M2) = NE3 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [sx, z0E3, NE3] <;> cplx_close

/-! ### First-order restoration of the EP for E1 (Eq. (14)) -/

/-- q(A₀(d, η)) for E1 as a function of the controls: d²/4 - η² + 3/4 - i(dη + 1). -/
theorem E1_q_controls (d η : ℂ) :
    q !![d/2 - (2 + η) * I - (1/2) * I, 1 - (1/2) * I; 1 - (1/2) * I, -d/2 - (2 - η) * I - (1/2) * I]
      = d ^ 2 / 4 - η ^ 2 + 3 / 4 - I * (d * η + 1) := by
  simp [q, trace_fin_two, det_fin_two]
  cplx_close

/-- Linearizing Eq. (14) at (d, η) = (-1, 1): the real system
∂q/∂d · δd + ∂q/∂η · δη = -z₀ tr(NT) = -κ₁ has the solution δd = -5, δη = 0
(per unit ε), and its real Jacobian determinant is -5/2. -/
theorem E1_restoration_first_order :
    let dqd : ℂ := (-1 : ℂ) / 2 - I * 1      -- ∂q/∂d at (-1, 1)
    let dqe : ℂ := -2 * 1 - I * (-1)         -- ∂q/∂η at (-1, 1)
    dqd * (-5) + dqe * 0 + z0E1 * trace (NE1 * TE1) = 0 ∧
      (dqd.re * dqe.im - dqe.re * dqd.im) = -(5 / 2) := by
  intro dqd dqe
  constructor
  · rw [E1_N_entries]
    simp [dqd, dqe, z0E1, TE1, trace_fin_two, mul_apply, Fin.sum_univ_two]
    cplx_close
  · simp [dqd, dqe]; norm_num

end Fbep
