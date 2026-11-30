# Lean 4 形式化

工具链：Lean 4 `v4.37.0-rc1` 和 Mathlib，版本由 `lake-manifest.json` 锁定。

10 个文件共 59 个定理，已全部通过 Lean 内核检查。
- 没有 `sorry`。
- 只依赖 Lean 的三个标准公理：`propext`、`Classical.choice`、`Quot.sound`。
- 检查结果见 `Axioms.lean`，它对全部 59 个定理逐个运行 `#print axioms`。

## 运行

```bash
cd /Users/kashi/finite-bandwidth-EP-paper/lean && export PATH=$HOME/.elan/bin:$PATH && lake build && lake env lean Axioms.lean
```

通过的标准：`lake build` 输出 “Build completed successfully”，并且 `Axioms.lean` 对每个定理都只列出上述三个公理。

## 与论文的对应

### 第一轮：纯代数核心

| Lean 定理 | 文件 | 论文中的位置 | 内容 |
|---|---|---|---|
| `q_eq_neg_det_tl`, `q_add`, `q_smul` | TwoByTwo | 引理 1、式 (10) | q(M) = −det N_M；q(M+E) = q(M) + tr(N_M E) + q(E) |
| `q_Aeff_expansion` | TwoByTwo | 定理 1、式 (8) | q(A₀ + εA₁ + ε²A₂) = εκ₁ + ε²Δ₂/4 + ε³R(ε)，对所有 ε 精确成立 |
| `trace_N_T_sq`, `D2_zero_contraction` | TwoByTwo | 定理 1 (ii)、式 (9) | Cayley–Hamilton；κ₁ = 0 时的 Δ₂ |
| `riccati_iff_fixed_point`, `Aeff_coefficients`, `A0_eq_B_sub_iS` | Coefficients | 式 (4)–(6)、附录 A | Riccati 方程与不动点形式等价；VX₁ = TA₀，VX₂ = UA₀² + T²A₀；任意 n、m |
| `corollary1` | Coefficients | 推论 1 | T = (2/ρ)S |
| `antiPT_symmetry` | Symmetry | 命题 2 第 1 步 | G A_r G⁻¹ = −Ā_r |
| `E1_*`, `E3_*`, `same_A0`, `counterexample_*` | Examples | 第 IV 节、推论 1 后的反例 | 由 B、V 算出 A₀、T、U；4κ₁ = −10 − 20i，Δ₂ = −102 − 164i，−25/16；κ₁ = 0 与 −5/2 |
| `E1_q_controls`, `E1_restoration_first_order` | Examples | 式 (14) | 一阶恢复与实 Jacobian 行列式 −5/2 |

### 第二轮：从“未形式化”部分拆出的代数与不等式

| Lean 定理 | 文件 | 论文中的位置 | 内容 |
|---|---|---|---|
| `block_triangular`, `simil_mul_similInv` | Reduction | 第 III A 节 | 若 X 满足 Riccati 方程，则 𝒮⁻¹A_r𝒮 是分块上三角，对角块为 A_eff 与 −(i/2)rP − XV |
| `charpoly_factorization` | Reduction | 第 III A 节 | det(z − A_r) = det(z − A_eff) · det(z − 快块)，即慢极点恰为 A_eff 的本征值 |
| `resolvent_identity` | Noise | 式 (A5) | χ_r − χ_∞ = χ_r(M_r − M_∞)χ_∞ |
| `im_part_diagonal`, `im_inv_lorentz`, `neg_im_sigma_posSemidef` | Noise | 附录 A 第 2 步 | −Im Σ_r = V diag(·) V† ⪰ 0 |
| `schur_right_inverse` | Noise | 命题 4 证明第 3 步 | 完整预解式的系统块就是 Schur 补 χ_r |
| `gamma_identity`, `S_unitary`, `norm_sq_identity`, `I_mul_sub_conj` | Noise | 命题 4 证明第 1、4 步 | G†ΓG = i(G − G†)；S†S = 1；‖L†GW‖² = i(W†GW − W†G†W) = −2 Im(w†Gw) |
| `det_reflected`, `eigen_reflect` | SymmetrySpectrum | 命题 2 | det(−z̄ − A) = (−1)^n · conj det(z − A)，所以谱关于 z ↦ −z̄ 对称 |
| `fixed_point_imag`, `delta_real` | SymmetrySpectrum | 命题 2 第 2–4 步 | z₀ 是纯虚数；慢极点对映回自身 ⇒ Δ 为实数（Δ ≤ 0 或 Δ ≥ 0 两种情形） |
| `E1_restoration_second_order`, `A0E1c_base` | Restoration | 式 (15) | 代入 d* = −1 − 5ε − (61/2)ε²、η* = 1 + ε²/2 后，q(A₀ + εTA₀ + ε²(UA₀² + T²A₀)) = ε³R(ε) 精确成立，R 是显式的 9 次多项式 |
| `lorentz_denominator_bound` | ResponseBound | 附录 A 第 1 步 | \|εω + iρ/2\| ≥ ρ/2 |
| `numerical_range_bound`, `resolvent_norm_bound` | ResponseBound | 附录 A 第 2 步 | 若 −Im⟨x, Mx⟩ ≥ d‖x‖²，则 ‖(ω − M)x‖ ≥ d‖x‖ |
| `large_freq_bound` | ResponseBound | 附录 A 第 3 步 | ‖(ω − M)x‖ ≥ (\|ω\| − R)‖x‖ |
| `max_bound` | ResponseBound | 附录 A 第 4 步 | \|ω\|·b(ω)² 的最大值是 (R + d)/d² |

### 第三轮：针对稳健性意见的推广

| Lean 定理 | 文件 | 论文中的位置 | 内容 |
|---|---|---|---|
| `Aeff_first_coefficient_detuned` | Robustness | 第 II、III 节（失谐的辅助模）、附录 A | 辅助模有固定失谐时 VX₁ = TA₀ − W，W = 4VP⁻¹Δ_aP⁻¹V† |
| `gamma_identity_right` | Robustness | 附录 A（温度不同） | GΓG† = i(G − G†) |
| `Sdag_dS` | Robustness | 附录 A（温度不同） | S†∂S = −iL†G†E′GL |

## 仍未形式化的部分

| 内容 | 原因 |
|---|---|
| Riccati 方程解 X(ε) 的存在性及其对 ε 的解析性（解析隐函数定理） | Mathlib 缺少矩阵空间上的解析隐函数定理 |
| "z₀ 附近的小圆盘里只有这两个慢极点"（本征值对参数的连续依赖） | 需要大量自行搭建 |
| 从 q 的展开推出极点的渐近 Θ(r^{−1/2})；命题 1 的一致性（Cauchy 估计）；命题 3 | 需要多变量解析函数的一致估计 |
| A_eff 中 ε³ 及更高阶的项不影响 q 的 ε²（式 (15) 依赖这一点） | 需要上一条的解析性 |
| 由各步拼出上界 (17) 和 (19) 的整体（算子范数的次可乘性） | 各步都已形式化，只差最后的组装 |
| 量子 Fisher 信息本身：相干态 QFI = 4‖∂α‖²；热态时除以 2n̄+1 | Mathlib 中没有 QFI 的定义 |
