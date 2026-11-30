/-
  Section III A, "Exact slow reduction": if X solves the Riccati equation (5), the similarity
  transform with 𝒮 = [[1, 0], [√ε X, 1]] makes A_r block upper triangular with diagonal blocks
  A_eff = B + V X and -(i/2) r P - X V.  Consequently the characteristic polynomial factorizes,
  det(z - A_r) = det(z - A_eff) · det(z - (-(i/2) r P - X V)),
  so the eigenvalues of A_r are exactly those of A_eff together with those of the fast block.

  To avoid square roots we use scalars s = √r and t = √ε with s t = 1, ε = t², r = s², which give
  s ε = t and r t = s.  (The existence and analyticity of X(ε) are not formalized here.)
-/
import Mathlib

open Matrix Complex

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

namespace Fbep

variable {n m : Type*} [Fintype n] [Fintype m] [DecidableEq n] [DecidableEq m]

/-- The similarity 𝒮 = [[1, 0], [t X, 1]] and its inverse [[1, 0], [-t X, 1]]. -/
def simil (t : ℂ) (X : Matrix m n ℂ) : Matrix (n ⊕ m) (n ⊕ m) ℂ := fromBlocks 1 0 (t • X) 1
def similInv (t : ℂ) (X : Matrix m n ℂ) : Matrix (n ⊕ m) (n ⊕ m) ℂ := fromBlocks 1 0 (-(t • X)) 1

theorem similInv_mul_simil (t : ℂ) (X : Matrix m n ℂ) : similInv t X * simil t X = 1 := by
  simp [simil, similInv, fromBlocks_multiply, ← fromBlocks_one]

theorem simil_mul_similInv (t : ℂ) (X : Matrix m n ℂ) : simil t X * similInv t X = 1 := by
  simp [simil, similInv, fromBlocks_multiply, ← fromBlocks_one]

/-- Block triangularization. -/
theorem block_triangular (B : Matrix n n ℂ) (V : Matrix n m ℂ) (P : Matrix m m ℂ)
    (X : Matrix m n ℂ) (s t r ε : ℂ) (hst : s * t = 1) (hε : ε = t ^ 2) (hr : r = s ^ 2)
    (hRic : ε • (X * (B + V * X)) = Vᴴ - (I / 2) • (P * X)) :
    similInv t X * fromBlocks B (s • V) (s • Vᴴ) ((-(I / 2) * r) • P) * simil t X
      = fromBlocks (B + V * X) (s • V) 0 ((-(I / 2) * r) • P - X * V) := by
  have hst' : t * s = 1 := by rw [mul_comm]; exact hst
  -- consequences of s t = 1:  s ε = t  and  r t = s
  have hsε : s * ε = t := by rw [hε]; linear_combination t * hst
  have hrt : r * t = s := by rw [hr]; linear_combination s * hst
  -- the Riccati equation multiplied by s
  have hRic' : t • (X * (B + V * X)) = s • Vᴴ - (s * (I / 2)) • (P * X) := by
    have := congrArg (fun Z => s • Z) hRic
    simp only [smul_smul, smul_sub, hsε] at this
    exact this
  have hRicN : t • (X * B) + t • (X * (V * X)) = s • Vᴴ - (s * (I / 2)) • (P * X) := by
    rw [← smul_add, ← Matrix.mul_add]; exact hRic'
  simp only [simil, similInv, fromBlocks_multiply, Matrix.one_mul, Matrix.mul_one, Matrix.zero_mul,
    Matrix.mul_zero, add_zero, zero_add, smul_zero]
  simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul, Matrix.neg_mul, Matrix.mul_neg,
    Matrix.add_mul, Matrix.mul_add, Matrix.mul_assoc, smul_neg, smul_add]
  congr 1
  · linear_combination (norm := module) hst' • (V * X)
  · linear_combination (norm := module) (-1 : ℂ) • hRicN + ((-t) * hst) • (X * (V * X))
      + ((-(I / 2)) * hrt) • (P * X)
  · linear_combination (norm := module) ((-1 : ℂ) * hst) • (X * V)

/-- Characteristic-polynomial factorization: the slow poles are exactly the eigenvalues of A_eff. -/
theorem charpoly_factorization (B : Matrix n n ℂ) (V : Matrix n m ℂ) (P : Matrix m m ℂ)
    (X : Matrix m n ℂ) (s t r ε z : ℂ) (hst : s * t = 1) (hε : ε = t ^ 2) (hr : r = s ^ 2)
    (hRic : ε • (X * (B + V * X)) = Vᴴ - (I / 2) • (P * X)) :
    det (z • (1 : Matrix (n ⊕ m) (n ⊕ m) ℂ) - fromBlocks B (s • V) (s • Vᴴ) ((-(I / 2) * r) • P))
      = det (z • (1 : Matrix n n ℂ) - (B + V * X))
        * det (z • (1 : Matrix m m ℂ) - ((-(I / 2) * r) • P - X * V)) := by
  set A := fromBlocks B (s • V) (s • Vᴴ) ((-(I / 2) * r) • P)
  have hT := block_triangular B V P X s t r ε hst hε hr hRic
  -- conjugate z - A by the similarity
  have hconj : similInv t X * (z • (1 : Matrix (n ⊕ m) (n ⊕ m) ℂ) - A) * simil t X
      = z • 1 - similInv t X * A * simil t X := by
    rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.mul_one, Matrix.smul_mul,
      similInv_mul_simil]
  have hdet1 : det (similInv t X) * det (simil t X) = 1 := by
    rw [← det_mul, similInv_mul_simil, det_one]
  have key : det (z • (1 : Matrix (n ⊕ m) (n ⊕ m) ℂ) - A)
      = det (similInv t X * (z • (1 : Matrix (n ⊕ m) (n ⊕ m) ℂ) - A) * simil t X) := by
    rw [det_mul, det_mul]
    linear_combination (-(det (z • (1 : Matrix (n ⊕ m) (n ⊕ m) ℂ) - A))) * hdet1
  rw [key, hconj, hT, ← fromBlocks_one, fromBlocks_smul, sub_eq_add_neg, fromBlocks_neg,
    fromBlocks_add]
  simp only [smul_zero, neg_zero, add_zero]
  rw [det_fromBlocks_zero₂₁, ← sub_eq_add_neg, ← sub_eq_add_neg]

end Fbep
