from pathlib import Path
import hashlib,json,shutil,difflib,zipfile,sys
root=Path('/Users/kashi/Documents/Codex/2026-11-26/zhe');stage=root/'work/iteration-02';src=Path('/Users/kashi/finite-bandwidth-EP-paper');out=root/'outputs';out.mkdir(exist_ok=True)
old=['paper.tex','paper.pdf','code/robustness.py','results/robustness.json']
new=['code/ringdown_validation.py','code/counterrotating_validation.py','code/test_round2.py','results/ringdown_validation.json','results/counterrotating_validation.json','ROUND2_REPRODUCIBILITY.txt']
readme='''Iteration 2 reproducibility (2026-11-29)

Dependencies: Python 3, NumPy, Matplotlib for figure regeneration; a TeX installation with REVTeX for the manuscript. The three new validation files require NumPy only and do not require SciPy.
From the source-package directory:
  python3 code/test_round2.py
  python3 code/ringdown_validation.py
  python3 code/counterrotating_validation.py
  python3 code/robustness.py
  python3 code/proof_checks.py
  python3 code/verify_all.py
  python3 code/extensions.py
  python3 code/noise_sensing.py
  pdflatex paper.tex
  bibtex paper
  pdflatex paper.tex
  pdflatex paper.tex

The ringdown Monte Carlo uses seed 20261129 and runs 200 trials for each of 8 settings (1600 fits). It is a local initialization and circular-white-noise check, not a global-identifiability or total-photon-budget test. Retained-tail SNR is defined in the manuscript.
The counter-rotating calculation assumes a specified coordinate-coupled auxiliary Hamiltonian and fixed local Markov damping. It checks mean-amplitude calibration only, not QFI in a non-RWA open-system model.

Verification in this iteration: 208 existing numerical/algebraic checks and 5 new unittest cases passed. The local runtime lacked Matplotlib, so existing plotting blocks were omitted when running their numerical checks. Existing figure PDFs were retained, not regenerated. The new NumPy-only validation programs ran in full. Lean kernel verification and literature searches were not rerun in this iteration.
The supplied manuscript remains a draft: author/affiliation/funding details need actual author information.
'''
(stage/'ROUND2_REPRODUCIBILITY.txt').write_text(readme)
report='''第二轮迭代记录（2026-11-29）

本轮目标：检查并改善实验信噪比估计、反旋转修正；本轮结束后停止，等待用户授权第三轮。

本轮发现及修复
1. 反旋转修正原文把 g²/ω0 的量级直接称为 EP 位移，进而断言 r=100 时为记忆位移的 10%。这缺少具体微观耦合及控制雅可比支撑。已删除器件无关的 10% 断言及含固定系数 20 的阈值，保留明确带条件的量级层次。
2. 新增示例 Hamiltonian sum g_j(a_j+a_j†)(c+c†)，直接 J 耦合保留旋波形式；固定局域 Markov 阻尼。导出 6×6 双倍漂移矩阵及静态修正 -C²/(2ω0)。该模型特定的修正作用包含共同频移、相干耦合及辅助模频移，不能等同为单个失谐控制的位移。
3. 数值解完整双倍模型与 RWA 的 EP：r=100、ω0/J=5000 时，恢复控制的差为 δd≈2.2972e-5、δη≈-0.0024721。静态近似的判别式误差在 ω0 从 2500 加倍到 5000、10000 时约缩小为原来的 1/4。明确说明这不扩展主文的被动散射 QFI 定理。
4. 原双极点 Sn 函数在精确 EP (Δ=0) 处除零。回归测试先观察到失败，再以整函数幂级数及解析极限修复。新增解析 Jacobian 和 SVD 形式的 Fisher 逆计算，避免差分及 Gram 矩阵显式求逆。
5. 原文的 Cramer–Rao 数字仅是局部下界，未检验实际拟合。在指定局部初始化和白噪声条件下新增 Gauss–Newton 拟合 Monte Carlo，r=30/100、已知/未知干扰参数、两种 SNR，共1600次。全部达到所定义收敛条件；MSE/CRB 在0.878–1.139之间。
6. 新发现尾部归一化会掩盖丢失信号的成本：40/r<=Jt<=4.8 窗口仅保留约0.1664%(r=30)和5.6530%(r=100)的规则瞬态能量。正文明确尾部 SNR 不能直接比较总成本，不称其为输入光子预算。
7. 完善数据可用性文字，准备实际源文件包和复现说明，不编造公开仓库或 DOI。

具体统计结果
200次/组，种子20261129，801个样本。真实信号来自全三模动态，拟合使用经验证的双慢极点尾部。
r=30，干扰参数已知，10%局部下界对应SNR：RMSE=10.67%；SNR提高十倍后为2.96%。
r=30，八实参数联合拟合：RMSE=9.47%；SNR提高十倍后为3.01%。
r=100，干扰参数已知：RMSE=9.43%；SNR提高十倍后为3.12%。
r=100，八实参数联合拟合：RMSE=10.46%；SNR提高十倍后为3.10%。
初始化明确使用真值附近的校准值，不宣称无先验的全局估计能力。噪声仅为独立圆对称复白噪声；200次/组的结果具有采样误差。

验证
原有208项：verification74、proof_checks49、extensions41、noise_sensing25、robustness19，全部通过。
新增5项unittest：精确EP信号及导数极限、robustness的EP辅助函数、解析导数、扰动初值无噪声拟合、反旋转渐近阶，全部通过。
1600次随机拟合0次未收敛；双倍模型EP残差均小于1e-8。
PDF成功编译，引用解析正常，无overfull警告；检查修改页及全篇缩略图，未见明显排版缺陷。
当前环境无Matplotlib：数值部分运行，原图保留。Lean验证、外部文献真实性及新颖性比较，本轮没有重新执行或检索。

再次检查后剩余问题（尚未处理，不计为已解决）
A. 全局初始化、实验漂移/有色噪声、有限带宽探测器及实际脉冲的入射光子成本尚未验证。
B. 示例反旋转模型不是具体超导器件模型；真实耦合网络、频率校准、耗散谱和器件非线性仍需实验参数。
C. 目前局部偏差和RMSE结果不能替代大规模覆盖率研究；没有声称严格达到无偏估计界。
D. 引文与新颖性定位尚需独立核查；本轮没有给出期刊录用或顶刊级别判断。
E. 作者、单位、致谢仍需真实信息；中文稿未同步。

建议第三轮：核查核心贡献与最近邻工作的区别，逐条核对关键引用及结论适用范围。只有用户确认后才执行。
'''
(out/'iteration-02-report.txt').write_text(report)
for a,b in [('paper.pdf','paper-iteration-02.pdf'),('paper.tex','paper-iteration-02.tex')]:shutil.copy2(stage/a,out/b)
diff=''
for name in ['paper.tex','code/robustness.py']:
 diff+=''.join(difflib.unified_diff((src/name).read_text().splitlines(True),(stage/name).read_text().splitlines(True),fromfile='before/'+name,tofile='after/'+name))
for name in new:
 diff+=''.join(difflib.unified_diff([],(stage/name).read_text().splitlines(True),fromfile='/dev/null',tofile='after/'+name))
(out/'iteration-02-changes.patch').write_text(diff)
with zipfile.ZipFile(out/'paper-iteration-02-source.zip','w',zipfile.ZIP_DEFLATED) as z:
 for f in ['paper.tex','paper.bbl','refs.bib','ROUND2_REPRODUCIBILITY.txt']:z.write(stage/f,f)
 for folder,pattern in [('code','*.py'),('results','*.json'),('figures','*.pdf')]:
  for p in (stage/folder).glob(pattern):z.write(p,str(p.relative_to(stage)))
if '--publish' in sys.argv:
 baseline=json.loads((stage/'baseline-sha256.json').read_text())
 for name,h in baseline.items():assert hashlib.sha256((src/name).read_bytes()).hexdigest()==h, 'Source changed; refusing overwrite: '+name
 for name in new:assert not (src/name).exists(),'New-file conflict: '+name
 backup=src/'archive/iteration-02-before-2026-11-29';backup.mkdir(parents=True,exist_ok=False)
 for name in old:
  (backup/name).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/name,backup/name)
 for name in old+new:shutil.copy2(stage/name,src/name)
 shutil.copy2(out/'iteration-02-report.txt',backup/'iteration-report.txt')
 for name in old+new:assert (src/name).read_bytes()==(stage/name).read_bytes()
 print('Published and verified',len(old+new),'files. Backup:',backup)
else:print('Prepared reviewable outputs at',out)
