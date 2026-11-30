/-
  Second-order restoration of the EP for E1 (Eq. (15)): with
  d*(ε) = -1 - 5ε - (61/2)ε²  and  η*(ε) = 1 + ε²/2,
  the discriminant of the second-order effective generator
  A₀ + ε T A₀ + ε² (U A₀² + T² A₀)  (Eq. (6)) vanishes through order ε².
  We prove the exact polynomial identity q(·) = ε³ R(ε), with R an explicit polynomial of degree 9
  (computed independently in exact rational arithmetic).  Terms of A_eff of order ε³ and higher only
  affect q at order ε³, which is not formalized here.
-/
import FbepProofs.Examples

open Matrix Complex

set_option maxHeartbeats 4000000

namespace Fbep

/-- E1 Markovian generator as a function of the controls (d, η). -/
noncomputable def A0E1c (d η : ℂ) : M2 :=
  !![d / 2 - (2 + η) * I - (1 / 2) * I, 1 - (1 / 2) * I; 1 - (1 / 2) * I, -d / 2 - (2 - η) * I - (1 / 2) * I]

theorem E1_restoration_second_order (ε : ℂ) :
    q (A0E1c (-1 - 5 * ε - (61 / 2) * ε ^ 2) (1 + ε ^ 2 / 2)
        + ε • (TE1 * A0E1c (-1 - 5 * ε - (61 / 2) * ε ^ 2) (1 + ε ^ 2 / 2))
        + ε ^ 2 • (UE1 * A0E1c (-1 - 5 * ε - (61 / 2) * ε ^ 2) (1 + ε ^ 2 / 2)
                     * A0E1c (-1 - 5 * ε - (61 / 2) * ε ^ 2) (1 + ε ^ 2 / 2)
                   + TE1 * TE1 * A0E1c (-1 - 5 * ε - (61 / 2) * ε ^ 2) (1 + ε ^ 2 / 2)))
      = ε ^ 3 * (((181/4 : ℂ) + (171/2 : ℂ) * I) * ε ^ 0 + ((6329/16 : ℂ) + (1657/4 : ℂ) * I) * ε ^ 1 + ((20433/8 : ℂ) + (2889/2 : ℂ) * I) * ε ^ 2 + ((59185/8 : ℂ) + (21835/4 : ℂ) * I) * ε ^ 3 + ((42417/4 : ℂ) + (14269/4 : ℂ) * I) * ε ^ 4 + ((174747/8 : ℂ) + (8801/2 : ℂ) * I) * ε ^ 5 + ((-63685/4 : ℂ) + (-57835/2 : ℂ) * I) * ε ^ 6 + ((-115097/2 : ℂ) + (-123279/2 : ℂ) * I) * ε ^ 7 + ((-1131245/8 : ℂ) + (-55795/4 : ℂ) * I) * ε ^ 8 + ((-13756553/64 : ℂ) + (-226737/8 : ℂ) * I) * ε ^ 9) := by
  simp [q, A0E1c, TE1, UE1, trace_fin_two, det_fin_two, mul_apply, Fin.sum_univ_two]
  ring_nf
  simp only [Complex.I_sq, Complex.I_pow_four,
    show I ^ 3 = -I by rw [pow_succ, I_sq]; ring,
    show I ^ 5 = I by rw [pow_succ, I_pow_four]; ring,
    show I ^ 6 = -1 by rw [show (6:ℕ) = 4 + 2 by rfl, pow_add, I_pow_four, I_sq]; ring,
    show I ^ 7 = -I by rw [show (7:ℕ) = 4 + 3 by rfl, pow_add, I_pow_four, pow_succ, I_sq]; ring,
    show I ^ 8 = 1 by rw [show (8:ℕ) = 4 + 4 by rfl, pow_add, I_pow_four]; ring]
  ring

/-- At ε = 0 the controls reduce to the Markovian EP point of E1. -/
theorem A0E1c_base : A0E1c (-1) 1 = A0E1 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [A0E1c, A0E1] <;> cplx_close

end Fbep
