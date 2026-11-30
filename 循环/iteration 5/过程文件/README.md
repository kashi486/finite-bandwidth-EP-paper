# 论文初稿：有限带宽如何展开异常点

- 稿件：`paper.tex` 与 `paper.pdf`，英文，REVTeX/PRA 格式。当前英文稿已完成第五轮迭代；中文稿尚未同步第四、第五轮及其间的参考文献更新。
- 参考文献：`refs.bib`（BibTeX，按 APS 建议带文章标题）。编译方法：`pdflatex paper && bibtex paper && pdflatex paper && pdflatex paper`；中文版用 `xelatex paper_zh && bibtex paper_zh && xelatex paper_zh && xelatex paper_zh`。
- 结构（2026-11-25 重写）：引言、模型、展开判据、算例、交叉与精确 EP、恢复 EP、对传感的意义、实现方案的参数要求、结论，附录 A 为证明，附录 B 为数值方法。重写前的版本保存在 `archive/`。
- 模型锁定：`model.md`（G1 待你确认）。
- 代码在 `code/` 目录（依赖见 `requirements.txt`，只需 numpy 和 matplotlib；已在 numpy 2.4.4、matplotlib 3.10.9 下测试）：

  | 脚本 | 内容 | 输出 |
  |---|---|---|
  | `fbep.py` | 模型与慢极点求根，算例 E1–E3 | 供另外两个脚本调用 |
  | `verify_all.py` | 主要数值检验 | 图 2 `fig2_unfolding`，图 4 `fig4_restoration_response`，`results/verification.json` |
  | `proof_checks.py` | 精确有理数核验证明中的代数 | `results/proof_checks.json` |
  | `extensions.py` | n 模推广、交叉、传感、平台表、反 PT 对称性 | 图 3 `fig3_crossover_sensing`，表 I，`results/extensions.json` |
  | `schematic.py` | 装置示意图 | 图 1 `fig1_schematic` |
  | `noise_sensing.py` | 噪声限制传感（哈密顿量参数、固定通道）：QFI 只依赖 χ_r，对 ω 一致 O(1/r)，趋近 EP 不发散；与完整散射矩阵核对 | 图 5 `fig5_noise_sensing`，`results/noise_sensing.json` |
  | `robustness.py` | 失谐辅助模、无局域损耗的响应界、各通道温度不同的 QFI、完整模型端口振铃的 Cramér–Rao 信噪比要求、暗模判据反例、反旋转项估计 | `results/robustness.json` |
  | `checks.py` | 统一的通过/失败判定（明确容差，失败时非零退出） | 被三个检验脚本调用 |

- 投稿相关：`cover_letter.md`。
- Lean 4 形式化：`lean/` 目录，共 59 个定理已由 Lean 内核检查通过，覆盖论文中已列明的一部分代数步骤与估计；新增解析论证不自动视为形式化证明；对应表和仍未形式化的部分见 `lean/README.md`。`lean/.lake/` 是 Mathlib 及其缓存（约 7.5 GB），可删除，重新运行 `lake exe cache get` 即可恢复。

每个检验脚本都把检查项连同容差写进各自 json 的 `checks` 字段：verify_all 74 项、proof_checks 49 项、extensions 41 项、noise_sensing 25 项、robustness 19 项，共 208 项。任何一项失败，脚本都会以非零状态退出。脚本会自动创建缺失的 `results/` 与 `figures/` 目录，`verify_all.py` 的终端输出同时写入 `results/verify_log.txt`。

重新运行（全部通过时最后打印 ALL PASSED）：

```bash
cd code && export MPLCONFIGDIR=.mpl && python3 verify_all.py && python3 proof_checks.py && python3 extensions.py && python3 noise_sensing.py && python3 robustness.py && python3 schematic.py && echo ALL PASSED
```

## 主张与证据

| 主张 | 证据类型 | 状态 |
|---|---|---|
| 定理 1(i)：(z₊−z₋)² = 4ε z₀ tr(NT) + O(ε²) | 解析证明（不变流形 / Riccati 精确约化加 q 的加法公式），外加三个算例的数值验证：E1 → −10−20i，E2 → −10(1−α⁻¹)，斜率 −0.500 | 已验证 |
| 定理 1(ii)：零收缩时，r(z₊−z₋) → ±z₀√(disc T + 4tr(NU)) | 解析证明；E3 的预测值 5/4，数值得到 1.2502，斜率 −1.000 | 已验证 |
| 推论：单一关联时间下 κ₁ = (2/ρ) z₀ tr(NS)，由 A₀ 与储库损耗矩阵 S 共同决定（只共享 A₀ 不够，文中给出反例） | 解析恒等式；数值上 ‖T − 2S‖ = 0 | 已验证 |
| 自能为标量时，EP 在充分大的有限 r 下精确保留 | 解析证明；E2 在 α = 1 时 F 的残差为 10⁻³¹ | 已验证 |
| 恢复分支二阶：d* = −1 − 5ε − (61/2)ε²，η* = 1 + ε²/2 | 用精确有理数逐阶解出，并由隐函数定理保证（实 Jacobian 行列式为 −5/2）；数值求解结果吻合 | 已验证 |
| 证明中的代数恒等式与展开系数（A₁ = TA₀，A₂ = UA₀² + T²A₀，Δ₂ 公式） | `code/proof_checks.py`：精确高斯有理数运算，恒等式各在 300 个随机实例上检验；E1–E3 的级数展开到 ε⁴ | 已验证 |
| 响应误差的频率一致界：若 D ⪰ d_min𝟙 且 d_min > 0，则对任意 r > 0 有 sup_{ω∈ℝ}‖χ_r(ω) − χ∞(ω)‖₂ ≤ C/r，其中 C = 4‖V‖²(R + d_min)/(ρ_min² d_min²)，R = ‖B‖ + 2‖V‖²/ρ_min；C 与 ω、r 均无关 | 严格证明（数值域估计加预解式恒等式，不需要 ε 很小）；E1 的 C = 10.549，与 proof_checks 的格点计算一致；数值上 r·sup 约为 0.56 | 已验证 |
| 恢复点是完整模型的二阶 EP | 全矩阵只有一个奇异值小于 10⁻¹⁴，且 F″ ≈ 2 | 已验证 |
| 实频响应在每个固定实频率处关于 ε 解析，偏差为 O(r⁻¹)，E1 中达到 Θ(r⁻¹) | 解析论证；数值上 r·sup → 0.560，ω = 1 处为 296/841（精确） | 已验证 |
| n 模推广：κ₁ = z₀ y†Tx（y、x 为 Jordan 归一化的左右向量） | Lidskii 定理加精确约化；三模被动算例在 r = 10⁶ 时与预测的相对偏差为 3×10⁻⁵ | 已验证 |
| 一致交叉：r²Δ = 4κ₁r + Δ₂ + O(1/r) 对参数一致成立，标度函数为 √\|1+x\|，x = 4κ₁r/Δ₂ | 联合解析性加 Cauchy 估计；θ 族数值上 r·sup 余项为 172、157、155（对应 r = 10²、10³、10⁴），数据塌缩到同一曲线 | 已验证 |
| 有限带宽模型自身的精确 EP，出现在 x = −1 + O(1/r) | 命题 3（反 PT 对称性）：G = diag(σ_z, Γ_a) 满足 G A_r G⁻¹ = −Ā_r，于是谱关于 z ↦ −z̄ 对称，慢极点对自映，Δ 为实数；再由介值定理和交叉命题得到零点，且 A_eff 非标量，所以零点是 EP 而不是对角简并。数值上对称残差恰为 0；二分法得到 x = −1.218、−1.018、−1.0018；A_r − z* 只有一个奇异值小于 2×10⁻¹³ | 已证明，已验证 |
| 在恢复的 EP 处，√δ 传感律保持，响应率 s(ε) = s∞ + O(ε) | 联合解析性；E1 的斜率为 0.5000，r·\|s/s∞ − 1\| → 3.64 | 已验证 |
| 在名义 Markov EP 处工作时，探测下限 δ_min ~ 4\|κ₁\|/(\|s∞\| r) | 由展开式直接推出；图 3(b) 中的虚线 | 已验证 |
| 不变流形约化本身 | 已知方法（Egusquiza 2013；Sanz–Solano–Egusquiza 2015），文中已注明出处，不作为新结果 | 背景知识 |
| 平台参数表：E1 的精确分裂与 EP 位移对比渐近公式，r = 10–1000 | `extensions.py` X4；r ≥ 100 时渐近公式误差小于 5% | 已验证 |
| 超导与腔磁子的参数要求 | 已降格为拟议方案。超导：三谐振器结构和 6 MHz / 2 MHz 的局域能量损耗都需要另外设计；要沿 g²/κ_a 固定的路径扫描，需要可调耦合器。腔磁子：κ_a/2π ≈ 224 MHz（能量线宽 = 2β_Lω_c）；g_L 是耗散耦合，不能直接当作 g，r ≈ 43 只是量级估计 | 已按外部审阅修正 |
| 命题 4（仅限哈密顿量参数 E = E†、通道与储库固定）：F_Q、F_p 只依赖 χ_r；\|F_r − F_∞\| ≤ C_F/r 对 ω 一致；F_Q 在 EP 处有界 | 解析证明（散射矩阵幺正性 + Schur 补 + 响应界）；与完整散射矩阵核对到 10⁻⁸；E1：r·sup\|ΔF_Q\| → 0.218，F_Q 在 δ ∈ [10⁻⁶, 10⁻³] 内变化小于 1%；恢复 EP（r = 100）处相差 1.01%。结论只说“不发散”，不说“无增强” | 已验证 |
| 结论与温度无关（一阶矩与线性响应） | 线性玻色系统的标准性质 | 论证 |
| Markov 层面共同通道与独立通道酉等价 | 数值验证到机器精度；属于初等或已知结论 | 背景知识 |

## 已完成的核查（2026-11-23）

- 在 `/Users/kashi/finite-bandwidth-EP-paper` 中重跑全部四个脚本，均正常退出；`proof_checks` 中所有精确检查都为 true。
- 用 arXiv API 逐条核对了 12 篇 arXiv 文献的作者、题名和期刊信息，更正两条：Zhang 应为 PRA 113, 023721 (2026)；Shen 应为 Laser Photonics Rev. e71535 (2026)。
- 新结论的查新，以及 Mastiukova 2609.13496 补充材料 XV–XVI 节的全文阅读，结果见 `查新报告_双模Markov与有限带宽EP.md` 的“G4 第二轮”。

## 待办（需要你本人完成）

1. **核对证明（G3）**：
   - 定理 1：Riccati 约化、q 的加法公式、Δ₂ 公式
   - 推论 1 与标量自能情形
   - 命题 1（一致交叉）、命题 2（传感）、命题 3（反 PT 对称性）、n 模公式 (eq:nmode)
   - 响应界 (eq:respbound) 的四步证明
   - 恢复 EP 的二阶系数
2. **核对实验参数**：Partanen 2019 与 Harder 2018（摘录自 arXiv HTML；Partanen 的 Methods 部分只看到转述）。
3. **判断工作点是否现实**：
   - J/2π = 1 MHz，κ_a/2π = 100 MHz，g/2π = 5 MHz
   - 局域损耗 D = diag(3, 1)J
4. **补充**：
   - 作者、单位、致谢
   - AI 使用声明
   - cover letter
   - 是否更换标题
5. **请同行看一眼**：查新没有覆盖 Google Scholar 和只发表在期刊上的论文。

## 已知局限（已写入论文）

- 只处理二阶 EP；主判据已推广到 n 模，但第二阶系数 Δ₂ 只对两模给出。
- 储库为洛伦兹谱之和；对极点和响应的结论与温度无关。
- 噪声分析只针对相干探测、真空或同温热输入的无源传感器；不涉及有源、非互易或非经典探测光的情形。不同温输入只给出位移部分，不是完整热输出 QFI；Kerr、纯退相干及非 RWA 的完整输出 QFI 仍未求解。
- 第 V 节的精确 EP 需要反 PT 对称性（命题 3）；没有这种对称性时，还需要再加一个实控制量。

## 第五轮更新（2026-11-29）

英文稿补充了无实轴暗模时的全频响应一致界，即使 D+S 为奇异矩阵也适用。M 必须是 Markov 预解式范数在整个实轴上的认证上界，不可仅取扫描网格最大值；本文奇异损耗算例有解析 M=1+sqrt(2)。同一证明把既有相干探针 QFI 的 O(1/r) 结论扩展到此情形，保持原有量子噪声与通道假设。

E1 的平方分裂一阶项为 (-10-20i)/r+(-2-4i)u+(-8+4i)v。有限带宽与失谐误差一阶同向；只凭一个复平方分裂，不能同时辨认带宽和两个未知控制漂移。新增校准误差传播、有限带宽局部反例及有效生成元扰动的判别式上界。数值容差是实验要求，不是实测稳定性。

新增复现命令（NumPy 即可）：

```bash
python3 code/test_round5.py
python3 code/calibration_bounds.py
python3 -m unittest discover -s code -p 'test_*.py' -v
```

新脚本写入 results/calibration_bounds.json。第五轮重新执行原有 208 项数值/代数检查及全部 15 项回归测试；原图保留。未重新执行 1600 次振铃 Monte Carlo、完整第四轮 Kerr 截断扫描或 Lean 内核检查。其旧结果随源码保留，但不是本轮新增验证。新增证明明确不列入原有 59 条 Lean 结果。完整复现说明见 ROUND5_REPRODUCIBILITY.txt。
