from pathlib import Path
import hashlib,json,shutil,difflib
root=Path('/Users/kashi/Documents/Codex/2026-11-26/zhe');stage=root/'work/iteration-01';src=Path('/Users/kashi/finite-bandwidth-EP-paper');out=root/'outputs';out.mkdir(exist_ok=True)
changes=['paper.tex','paper.pdf','code/robustness.py','results/robustness.json']
report='''第一轮迭代记录（2026-11-29）

本轮以开始执行时的当前 paper.tex/paper.pdf 为基线。暗模判据、E3 振幅、QFI 退相干限制已经由当前版本修正，本轮检查后保留，不重复计为本轮修改。

本轮修复及改进
1. 复数 P：明确 S=SR+iSI，Hamiltonian 位移来自 -iS 的厄米部分 SI，损耗为 SR。将推广范围限定为自能展开和 Riccati 约化，不将实 P 的对称性和显式响应常数直接推广。
2. 失谐 Riccati 方程：将附录左侧的含混且错误的加号文字改为完整方程 ε[X(B+VX)-Δa X]=V†-iPX/2。原有 X1 和 A1 系数不变。
3. 恢复 EP：明确需要 Re q、Im q 相对两个实控制量的 Jacobian 非奇异，单凭控制量数量不足以保证恢复。
4. 测量方式：删除实验段落中必须由瞬态提取的排他判断，明确可由校准复频谱或瞬态推断极点，极点分裂不等于可分辨的双峰。
5. QFI 范围：摘要和结论明确相干探针、真空或共同热占据输入，以及固定正耗散下界，不泛指所有被动量子传感器。
6. 信噪比：原程序在 t>=40/r 的尾部验证双极点拟合，却在 t>=0 的整个区间计算 Fisher 信息。本轮统一拟合、求导及信号能量积分窗口为 40/r<=Jt<=4.8，排除快辅助极点的早期影响。补全圆对称复白噪声、复判别式 RMS 相对误差和尾部能量 SNR 定义。

重算结果（尾部能量 SNR，不是总输入资源）
r=30：仅 Δ 未知，35.685 dB；平均极点、Δ、两个复振幅联合拟合，75.360 dB。
r=100：仅 Δ 未知，53.993 dB；上述联合拟合，80.129 dB。
正文相应取整为 36/75 dB 和 54/80 dB。这些是指定模型的局部 Cramer–Rao 下界，不表示已有估计器达到该性能。

验证
数值检查：verification 74/74、proof_checks 49/49、extensions 41/41、noise_sensing 25/25、robustness 19/19，总计 208/208。
Matplotlib 不在当前 Python 环境中；绘图部分未执行，数值检查部分通过独立运行入口执行，原有图保留。
窗口回归：修复前，独立检查在 Fisher 信息使用未经验证的早期数据处失败；修复后通过。
网格从 24001 加密为 48001，SNR 最大差异约 0.0013 dB；差分步长减半/加倍，结果稳定。
PDF 经两次 pdflatex 编译；无未解析引用和 overfull 警告。抽查修改页面及全篇缩略图未见明显裁切或重叠。仍存在模板原有的 nameref/PDF 书签警告。
本轮没有执行 Lean 构建，不能据此重新认证形式化证明。

复查后仍待处理（下一轮候选，尚未开始）
1. 逐项核对参考文献、最近工作的实际内容与本文新颖性边界，本轮未进行外部文献核验。
2. 实验资源模型：尾部 SNR 与总入射光子数、采集效率和有限时间估计器性能尚未建立对应；需要噪声仿真和明确实验协议。
3. 超导与磁振子实现中的反旋转项目前是量级估计，应结合微观耦合 Hamiltonian 及校准过程判断是否可达到所述数值精度。
4. 作者、单位、致谢与数据可用性段落仍是占位内容，需要作者提供真实信息，不能代填。
5. 本轮只修订英文稿；中文稿未同步，不应将其视为本轮修订稿的逐句对应版本。

停止规则：第一轮结束后停止。仅在用户明确确认后启动第二轮。
'''
(out/'iteration-01-report.txt').write_text(report)
for a,b in [('paper.pdf','paper-iteration-01.pdf'),('paper.tex','paper-iteration-01.tex')]:shutil.copy2(stage/a,out/b)
diff=''
for name in ['paper.tex','code/robustness.py']:
 diff+=''.join(difflib.unified_diff((src/name).read_text().splitlines(True),(stage/name).read_text().splitlines(True),fromfile='before/'+name,tofile='after/'+name))
(out/'iteration-01-changes.patch').write_text(diff)
if '--publish' in __import__('sys').argv:
 baseline=json.loads((stage/'baseline-sha256.json').read_text())
 for name,h in baseline.items():assert hashlib.sha256((src/name).read_bytes()).hexdigest()==h, 'Source changed; aborting to avoid overwrite: '+name
 backup=src/'archive/iteration-01-before-2026-11-29';backup.mkdir(parents=True,exist_ok=False)
 for name in changes:
  (backup/name).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/name,backup/name)
 for name in changes:shutil.copy2(stage/name,src/name)
 shutil.copy2(out/'iteration-01-report.txt',backup/'iteration-report.txt')
 for name in changes:assert (src/name).read_bytes()==(stage/name).read_bytes()
 print('Published and verified four files; original versions backed up at',backup)
else:print('Reviewable outputs prepared at',out)
