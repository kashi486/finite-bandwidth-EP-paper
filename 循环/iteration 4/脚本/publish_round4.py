from pathlib import Path
import csv,json,hashlib,shutil,difflib,zipfile,sys
root=Path('/Users/kashi/Documents/Codex/2026-11-26/zhe');stage=root/'work/iteration-04';src=Path('/Users/kashi/finite-bandwidth-EP-paper');out=root/'outputs'
old=['paper.tex','paper.pdf','refs.bib','paper.bbl']
new=['code/physical_effects.py','code/test_physical_effects.py','results/physical_effects.json','ROUND4_REPRODUCIBILITY.txt']
readme='''Iteration 4 reproducibility (2026-11-29)

New numerical checks require Python 3 and NumPy only:
  python3 code/test_physical_effects.py
  python3 code/physical_effects.py

Results are written to results/physical_effects.json. All rates are in J units. Counter-rotation uses the explicit coordinate-coupled auxiliary model of Appendix A, with fixed local damping. Kerr/phase calculations solve a finite Fock-space Lindblad equation. They do not use mean-field factorization. Occupation cutoffs are maximum total excitations (3 and 4 for three modes; 14 and 18 for the thermal single mode). Positivity, trace and stationary residuals are checked. The colored-phase example is a free scalar mode with commuting classical Gaussian frequency noise, not the full coupled device.

Existing regression commands:
  python3 code/test_round2.py
  python3 code/identifiability_check.py
  python3 code/proof_checks.py
  python3 code/verify_all.py
  python3 code/extensions.py
  python3 code/noise_sensing.py
  python3 code/robustness.py
Existing plot-generating scripts additionally require Matplotlib. Plot generation was omitted in the local runtime; original figures were retained. Existing numerical checks were executed separately.

To reproduce the unchanged local statistical experiment from iteration 2:
  python3 code/ringdown_validation.py
This experiment was not rerun in iteration 4.

Manuscript build requires TeX, REVTeX4-2 and BibTeX:
  pdflatex paper.tex
  bibtex paper
  pdflatex paper.tex
  pdflatex paper.tex

The calculations establish results within the specified models. They do not establish an experimentally calibrated Kerr coefficient, bath spectrum, total incident-photon budget, or full non-RWA/nonlinear/dephasing output-state QFI. No new Lean kernel proof is claimed.
'''
(stage/'ROUND4_REPRODUCIBILITY.txt').write_text(readme)
report='''第四轮迭代记录（2026-11-29）

目标：集中处理反旋转、Kerr非线性和退相干的影响。完成本轮后停止，等待用户确认下一轮。

一、本轮发现的问题与处理

1. 反旋转：前版只有示例Hamiltonian下的静态修正和数值校准，未控制校准后剩余的频率依赖误差。
已补精确负频率扇区的Schur消元、自能余项范数界和频带一致响应界。设a=Z+||Ar||<2ω0，ηcr=||C||²a/[2ω0(2ω0-a)]，在静态模型振幅耗散下界d*>ηcr时，响应误差≤ηcr/[d*(d*-ηcr)]。这是所选固定局域阻尼模型的解析界，系统子块也满足。
E1、r=100、ω0/J=5000、|ω|≤10J：ηcr/J≈3.066e-5，响应界≈3.066e-5/J，201点频带扫描最大误差≈4.374e-6/J。r=30、300也通过，所测双倍矩阵均稳定。有限网格只是核验，频带一致性来自解析不等式。
局限明确写入正文：非RWA的真实噪声与耗散需要另行选择裸态/缀饰态跃迁算符和浴谱；该界不覆盖错误耗散模型造成的误差。

2. 非线性：原来“忽略Kerr只需弱驱动”不充分。
已给出含Kerr、驱动和纯退相干的显式Lindblad方程，推导精确第一矩方程，保留K<a†aa>而不擅自闭合。在真空的零驱动线性响应中，Kerr在零/单激发相干子空间严格为零；有限热占据时这一结论不能直接使用。
新增三模量子稳态计算：r=30、K1=K2=J，f/J=0.03、0.1、0.3时，平均响应相对误差约2.066e-5、2.296e-4、2.068e-3。存在指定白退相干时相应误差约1.859e-5、2.066e-4、1.861e-3。低驱动误差随f²缩小。负Kerr K1=K2=-J的最强驱动也检查，误差约0.2065%和0.1820%。
总激发数截断3升到4，最强驱动平均振幅相对变化小于6e-7；检查密度矩阵迹、正性和稳态残差。上述是指定频率处的平均响应检查，不是非线性极点或QFI验证。
新增反例：单模平坦速率热Lindblad模型，K/J=κ/J=1、n_th=0.2，f/J从0.001减半到0.0005时，α/f仍约(0.819762-0.248234i)/J，与线性值1/J有约31%的复响应范数差。Fock截断14升到18，响应差约3.56e-12/J。因此必须同时约束背景热占据，不能仅减小探针。
还区分平均场切线矩阵中的正常项2K|α|²与反常项Kα²；该倍增矩阵不是原被动生成元，不能直接套用主定理。Kn/J远小于1/r（首阶收缩为零时可能需远小于1/r²）仅作为污染判别式的尺度指南，不当作普遍充分条件。

3. 退相干：平均振幅等效衰减与真实能量损耗/输出态统计必须分开。
明确定义白纯退相干跳跃算符sqrt(2γphi)n，证明K=0时第一矩精确使用D+Phi。E1的Markov EP控制需随退相干差重新校准：eta=1-(γphi1-γphi2)/2，d=-1保持。不能直接保留原标称EP。
单模解析与主方程交叉验证：alpha=f/(κ+γphi)，n=|f|²/[κ(κ+γphi)]，非相干占据与相干占据之比为γphi/κ。κ=1、γphi=0.3、f=0.2时，alpha=0.153846、n=0.0307692、额外非相干占据0.00710059。把它当成能量损耗会得到相同均值但错误的相干态统计，因此原QFI不能照搬。
有色相位噪声：补上自由单模的平稳零均值经典Gaussian频率噪声解析包络及白噪声极限。误差上界exp(γphi tauphi)-1只对该标量对易例子成立；没有伪称它适用于各腔独立涨落的耦合系统。

4. 实验校准要求：补充能量损耗与相干线宽分开测量、低功率外推、背景占据与Kerr系数表征、相位噪声相关时间表征，并强调对比对象是目标判别式误差，不只是总线宽。建议以低占据重复测量积累信号，避免把增加瞬时功率与增加平均次数等同。

二、验证
208项原有数值/代数检查重新通过；此前5项回归测试通过；新增5项物理模型回归测试通过；第三轮等谱检查通过。新增物理模型脚本完整执行，截断收敛、迹、正性、稳态残差及范数界检查通过。
未重复第二轮1600次Monte Carlo，未重新运行Lean内核验证。环境无Matplotlib，保留原图，不宣称重新绘图。
论文重新运行BibTeX和pdflatex，最终14页；修改公式换行后无overfull、未解析引用或LaTeX错误。检查新增附录页和全篇缩略图。
新增文献：Beaudoin, Gambetta, Blais, Phys. Rev. A84,043832(2011)，DOI10.1103/PhysRevA.84.043832，依据APS正式记录。引用用于裸态/缀饰态耗散建模的区别，不将其量子比特模型数值直接移植到本文。

三、仍未解决，不能声称已验证
1. 包含非RWA、Kerr及有色相位噪声的统一真实器件输出态QFI尚未求解；本轮没有证明原相干探针QFI公式在这些扩展下仍成立。
2. 反旋转响应界依赖固定局域阻尼假设。真实耦合电路的浴谱、缀饰耗散和校准误差需要实际器件模型；不能把示例数字当成硬件保证。
3. 非线性稳态验证仅覆盖所列参数和探针频率；非线性EP的位置、全频段误差界、多稳态或强驱动行为没有验证。
4. 有色噪声的完整耦合系统、相关/非Gaussian噪声尚未求解；单模解析例子不能替代这些计算。
5. 现实漂移、系统参数误差和总入射光子成本仍未验证；作者信息和中文稿同步仍需处理。

本轮结论：已把这三类影响的部分处理推进到明确假设、解析边界和主方程验证；没有把条件化结果表述为全面排除物理风险。下一轮须由用户明确确认后才开始。
'''
(out/'iteration-04-report.txt').write_text(report)
for a,b in [('paper.pdf','paper-iteration-04.pdf'),('paper.tex','paper-iteration-04.tex')]:shutil.copy2(stage/a,out/b)
with (out/'iteration-03-citation-audit.tsv').open() as f:rows=list(csv.reader(f,delimiter='\t'))
rows.append(['Beaudoin2011','https://journals.aps.org/pra/abstract/10.1103/PhysRevA.84.043832','第四轮新增：正式题名、作者、DOI与摘要核查；支持非RWA耗散建模的范围说明，不移植其器件数值'])
with (out/'iteration-04-citation-audit.tsv').open('w') as f:csv.writer(f,delimiter='\t').writerows(rows)
diff=''
for name in ['paper.tex','refs.bib']:
 diff+=''.join(difflib.unified_diff((src/name).read_text().splitlines(True),(stage/name).read_text().splitlines(True),fromfile='before/'+name,tofile='after/'+name))
for name in new[:2]:diff+=''.join(difflib.unified_diff([],(stage/name).read_text().splitlines(True),fromfile='/dev/null',tofile='after/'+name))
(out/'iteration-04-changes.patch').write_text(diff)
with zipfile.ZipFile(out/'paper-iteration-04-source.zip','w',zipfile.ZIP_DEFLATED) as z:
 for f in ['paper.tex','paper.bbl','refs.bib','ROUND4_REPRODUCIBILITY.txt']:z.write(stage/f,f)
 for folder,pattern in [('code','*.py'),('results','*.json'),('figures','*.pdf')]:
  for f in (stage/folder).glob(pattern):z.write(f,str(f.relative_to(stage)))
 z.write(out/'iteration-04-report.txt','iteration-04-report.txt')
 z.write(out/'iteration-04-citation-audit.tsv','iteration-04-citation-audit.tsv')
if '--publish' in sys.argv:
 for name,h in json.loads((stage/'baseline-sha256.json').read_text()).items():assert hashlib.sha256((src/name).read_bytes()).hexdigest()==h,'Source changed: '+name
 for name in new:assert not (src/name).exists(),'New file conflict: '+name
 backup=src/'archive/iteration-04-before-2026-11-29';backup.mkdir(parents=True,exist_ok=False)
 for name in old:
  (backup/name).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/name,backup/name)
 for name in old+new:shutil.copy2(stage/name,src/name)
 shutil.copy2(out/'iteration-04-report.txt',backup/'iteration-report.txt')
 for name in old+new:assert (src/name).read_bytes()==(stage/name).read_bytes()
 print('Published and verified',len(old+new),'files. Backup:',backup)
else:print('Prepared reviewable outputs and source package.')
