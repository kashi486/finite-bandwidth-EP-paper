/-
  Lemma 1 and the algebraic core of Theorem 1 of the paper
  "Memory anisotropy controls how finite reservoir bandwidth unfolds an exceptional point".

  Everything here is exact algebra for 2×2 complex matrices; no analysis is involved.
  Notation (paper):  q(M) = (tr M)^2/4 - det M,   N_M = M - (tr M/2)·1  (traceless part).
-/
import Mathlib

open Matrix

set_option linter.unusedSimpArgs false

namespace Fbep

/-- 2×2 complex matrices. -/
abbrev M2 := Matrix (Fin 2) (Fin 2) ℂ

/-- q(M) = (tr M)^2/4 - det M, so that (λ₊ - λ₋)^2 = 4 q(M). -/
noncomputable def q (M : M2) : ℂ := (trace M) ^ 2 / 4 - det M

/-- traceless part N_M = M - (tr M / 2) · 1. -/
noncomputable def tl (M : M2) : M2 := M - (trace M / 2) • (1 : M2)

/-! ### Lemma 1 -/

/-- Lemma 1 (first part): q(M) = - det N_M. -/
theorem q_eq_neg_det_tl (M : M2) : q M = - det (tl M) := by
  simp [q, tl, det_fin_two, trace_fin_two, Matrix.one_apply]
  ring

/-- Lemma 1 (second part), Eq. (10): q(M+E) = q(M) + tr(N_M E) + q(E). -/
theorem q_add (M E : M2) : q (M + E) = q M + trace (tl M * E) + q E := by
  simp [q, tl, det_fin_two, trace_fin_two, Matrix.one_apply, Matrix.mul_apply, Fin.sum_univ_two]
  ring

/-- q is homogeneous of degree two. -/
theorem q_smul (c : ℂ) (M : M2) : q (c • M) = c ^ 2 * q M := by
  simp only [q, trace_smul, det_smul, Fintype.card_fin, smul_eq_mul]
  ring

/-- q of a product with a determinant-zero factor. -/
theorem q_mul_of_det_zero (T N : M2) (hN : det N = 0) : q (T * N) = (trace (N * T)) ^ 2 / 4 := by
  simp only [q, det_mul, hN, mul_zero, sub_zero]
  rw [trace_mul_comm]

/-! ### Properties of a second-order EP:  A₀ = z₀ + N,  N² = 0,  tr N = 0 -/

/-- A traceless nilpotent 2×2 matrix has zero determinant. -/
theorem det_eq_zero_of_nilpotent (N : M2) (hN : N * N = 0) (htr : trace N = 0) : det N = 0 := by
  have h00 := congrFun (congrFun hN 0) 0
  simp [Matrix.mul_apply, Fin.sum_univ_two] at h00
  rw [trace_fin_two] at htr
  rw [det_fin_two]
  linear_combination N 0 0 * htr - h00

/-- tr(N X N) = 0 when N² = 0. -/
theorem trace_N_mul_N (N : M2) (hN : N * N = 0) (X : M2) : trace (N * X * N) = 0 := by
  rw [trace_mul_comm, ← Matrix.mul_assoc, hN, Matrix.zero_mul, trace_zero]

/-! ### Theorem 1: expansion of q(A_eff) -/

/-- Second-order coefficient Δ₂/4 of Eq. (8). -/
noncomputable def D2quarter (z0 : ℂ) (N T U : M2) : ℂ :=
  z0 ^ 2 * (q T + trace (N * U))
    + z0 * (2 * trace (N * T * T) - trace T * trace (N * T) / 2)
    + (trace (N * T)) ^ 2 / 4

/-- Theorem 1 (algebraic core).  Let A₀ = z₀·1 + N with N² = 0 and tr N = 0, and let
A_eff = A₀ + ε A₁ + ε² A₂ with A₁ = T A₀ and A₂ = U A₀² + T² A₀ (Eq. (6)).  Then
q(A_eff) = ε κ₁ + ε² Δ₂/4 + ε³ R(ε) exactly, with κ₁ = z₀ tr(NT), Δ₂ from Eq. (8), and the
explicit remainder R(ε) = tr(N_{A₁} A₂) + ε q(A₂). -/
theorem q_Aeff_expansion (z0 ε : ℂ) (N T U : M2) (hN : N * N = 0) (htr : trace N = 0) :
    let A0 : M2 := z0 • (1 : M2) + N
    let A1 : M2 := T * A0
    let A2 : M2 := U * A0 * A0 + T * T * A0
    q (A0 + ε • A1 + ε ^ 2 • A2)
      = ε * (z0 * trace (N * T)) + ε ^ 2 * D2quarter z0 N T U
        + ε ^ 3 * (trace (tl A1 * A2) + ε * q A2) := by
  intro A0 A1 A2
  have hdet : det N = 0 := det_eq_zero_of_nilpotent N hN htr
  -- trace and traceless part of A₀
  have htrA0 : trace A0 = 2 * z0 := by
    simp only [A0, trace_add, trace_smul, trace_one, Fintype.card_fin, htr, smul_eq_mul]
    push_cast; ring
  have htlA0 : tl A0 = N := by
    simp only [tl, htrA0, A0]
    rw [show (2 * z0 / 2 : ℂ) = z0 by ring]
    abel
  have hqA0 : q A0 = 0 := by rw [q_eq_neg_det_tl, htlA0, hdet, neg_zero]
  -- split off the zeroth order with Lemma 1
  have hsplit : A0 + ε • A1 + ε ^ 2 • A2 = A0 + ε • (A1 + ε • A2) := by
    simp only [A2, smul_add, smul_smul, ← pow_two]; abel
  rw [hsplit, q_add, hqA0, htlA0, q_smul, q_add, q_smul]
  -- first-order trace:  tr(N A₁) = z₀ tr(NT)
  have h1 : trace (N * A1) = z0 * trace (N * T) := by
    simp only [A1, A0, Matrix.mul_add, Matrix.mul_smul, Matrix.mul_one, trace_add, trace_smul,
      smul_eq_mul]
    rw [← Matrix.mul_assoc, trace_N_mul_N N hN, add_zero]
  -- second-order traces
  have hA0sq : A0 * A0 = z0 ^ 2 • (1 : M2) + (2 * z0) • N := by
    simp only [A0, Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul, Matrix.mul_smul,
      Matrix.one_mul, Matrix.mul_one, smul_smul, hN, add_zero]
    rw [pow_two]; module
  have h2 : trace (N * A2) = z0 ^ 2 * trace (N * U) + z0 * trace (N * T * T) := by
    have e1 : trace (N * (U * A0 * A0)) = z0 ^ 2 * trace (N * U) := by
      rw [Matrix.mul_assoc U, hA0sq]
      simp only [Matrix.mul_add, Matrix.mul_smul, Matrix.mul_one, trace_add, trace_smul,
        smul_eq_mul]
      rw [← Matrix.mul_assoc, trace_N_mul_N N hN]; ring
    have e2 : trace (N * (T * T * A0)) = z0 * trace (N * T * T) := by
      simp only [A0, Matrix.mul_add, Matrix.mul_smul, Matrix.mul_one, trace_add, trace_smul,
        smul_eq_mul]
      rw [show N * (T * T * N) = N * (T * T) * N by simp only [Matrix.mul_assoc],
        trace_N_mul_N N hN, add_zero, Matrix.mul_assoc]
    simp only [A2, Matrix.mul_add, trace_add, e1, e2]
  have h3 : q A1 = z0 ^ 2 * q T + z0 * (trace (N * T * T) - trace T * trace (N * T) / 2)
      + (trace (N * T)) ^ 2 / 4 := by
    have hA1 : A1 = z0 • T + T * N := by
      simp only [A1, A0, Matrix.mul_add, Matrix.mul_smul, Matrix.mul_one]
    rw [hA1, q_add, q_smul, q_mul_of_det_zero T N hdet]
    have : trace (tl (z0 • T) * (T * N)) = z0 * (trace (N * T * T) - trace T * trace (N * T) / 2) := by
      simp only [tl, trace_smul, smul_eq_mul, Matrix.sub_mul, Matrix.smul_mul, Matrix.one_mul,
        trace_sub, trace_smul]
      rw [show T * (T * N) = (T * T) * N by rw [Matrix.mul_assoc], trace_mul_comm (T * T) N,
        trace_mul_comm T N, ← Matrix.mul_assoc]
      ring
    rw [this]
  -- assemble
  simp only [Matrix.mul_add, Matrix.mul_smul, trace_add, trace_smul, smul_eq_mul]
  rw [h1, h2, h3]
  unfold D2quarter
  ring

/-- Theorem 1 (ii), algebraic part: by Cayley–Hamilton, tr(NT²) = tr T · tr(NT) for traceless N. -/
theorem trace_N_T_sq (N T : M2) (htr : trace N = 0) :
    trace (N * T * T) = trace T * trace (N * T) := by
  simp [trace_fin_two, Matrix.mul_apply, Fin.sum_univ_two] at htr ⊢
  linear_combination (T 0 1 * T 1 0 - T 0 0 * T 1 1) * htr

/-- Theorem 1 (ii): if κ₁ = 0, i.e. tr(NT) = 0 (with z₀ ≠ 0 or not), then
Δ₂/4 = z₀² [q(T) + tr(NU)], and 4 q(T) = (tr T)² - 4 det T, which is Eq. (9). -/
theorem D2_zero_contraction (z0 : ℂ) (N T U : M2) (htr : trace N = 0) (hk : trace (N * T) = 0) :
    D2quarter z0 N T U = z0 ^ 2 * (q T + trace (N * U)) ∧
      4 * q T = (trace T) ^ 2 - 4 * det T := by
  refine ⟨?_, ?_⟩
  · unfold D2quarter
    rw [trace_N_T_sq N T htr, hk]; ring
  · unfold q; ring

end Fbep
