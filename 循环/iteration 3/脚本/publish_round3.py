from pathlib import Path
import re,csv,json,hashlib,shutil,difflib,zipfile,sys
root=Path('/Users/kashi/Documents/Codex/2026-11-26/zhe');stage=root/'work/iteration-03';src=Path('/Users/kashi/finite-bandwidth-EP-paper');out=root/'outputs'
primary={
'ElGanainy2018':('https://www.nature.com/articles/nphys4323','出版记录及摘要；无须修改'),
'Ozdemir2019':('https://www.nature.com/articles/s41563-019-0304-9','出版记录；无须修改'),
'MiriAlu2019':('https://www.science.org/doi/10.1126/science.aar7709','本轮主站读取失败；保留，未据此认定错误，也不计为直接核实'),
'Heiss2012':('https://doi.org/10.1088/1751-8113/45/44/444016','出版记录及摘要；无须修改'),
'MetelmannClerk2015':('https://journals.aps.org/prx/abstract/10.1103/PhysRevX.5.021025','出版记录及摘要；补 DOI'),
'Zhang2025':('https://arxiv.org/abs/2509.00724','预印本记录及摘要、APS113卷2期目录交叉核对；引用键不代表出版年份'),
'Garraway1997':('https://journals.aps.org/pra/abstract/10.1103/PhysRevA.55.2290','出版记录及摘要；补 DOI'),
'Tamascelli2018':('https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.120.030402','出版记录及摘要；伪模等价条件须区分完整量子态与振幅动力学'),
'Mastiukova2026':('https://arxiv.org/html/2609.13496','选读补充材料XV.2：已有平方根分裂及固定时间O(1/kappa)传播界；不是本文首次发现'),
'GhoshBhattacharya2026':('https://arxiv.org/html/2603.22130','选读IV及附录：已有模型特定自能、EP位移和完整矩阵重根；另核对APS正式记录'),
'Sharaf2018':('https://journals.aps.org/pra/abstract/10.1103/PhysRevA.97.013854','正式题名和作者列表更正；删除不在出版记录中的Sara Darbari；补 DOI'),
'Shen2026':('https://onlinelibrary.wiley.com/doi/10.1002/lpor.71535','正式出版记录及摘要；采用出版版作者，不以早期预印本作者顺序替换'),
'Lin2025':('https://www.nature.com/articles/s41467-025-56242-w','正式记录及摘要：PMEOM/HEOM与更高阶EP；补 DOI'),
'Holst2026':('https://arxiv.org/html/2610.26620','预印本记录、摘要及结构：反应坐标与信息回流；没有完成逐式复算'),
'Longhi2026':('https://advanced.onlinelibrary.wiley.com/doi/10.1002/qute.70277','出版记录、摘要及结论：延迟波导QED；补 DOI'),
'Ali2026':('https://arxiv.org/abs/2606.27403','预印本真实；主题是暗态电池协议，移出原引言宽泛支持性引文，bib条目保留'),
'Chen2026':('https://arxiv.org/html/2611.13221','预印本摘要及结构：系数EP到读出依赖的态特征，改为支持这一具体论述'),
'Egusquiza2013':('https://arxiv.org/abs/1309.0628','预印本记录；一般绝热消去展开属于已有方法'),
'Sanz2015':('https://link.springer.com/chapter/10.1007/978-4-431-55342-7_12','出版社引用格式为2016；补正式书名、丛书、页码、编辑和章节 DOI；另读arXiv1503.01369的式7--16'),
'Wilkey2023':('https://www.nature.com/articles/s42005-023-01426-3','更正为出版版题名Theoretical and experimental characterization of non-Markovian anti-parity-time systems；补 DOI'),
'ZhangPRL2025':('https://journals.aps.org/prl/abstract/10.1103/jk6y-55xp','出版记录与arXiv2503.06977摘要；明确为Liouvillian EP实验；补 DOI'),
'Lidskii1966':('https://cs.nyu.edu/~overton/papers/lidskii_refs.html','作者勘误说明确认英文版6(1966)73--85；原稿年份正确，不误改为Moro原文中的1965；补 DOI'),
'Moro1997':('https://epubs.siam.org/doi/10.1137/S0895479895294666','正式记录及原文摘要：分数幂分裂及系数是已有理论；补 DOI'),
'Kato':('https://link.springer.com/book/10.1007/978-3-642-66282-9','出版社书目；1995重印版可用，未声称逐章复读'),
'Wiersig2014':('https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.112.203901','正式记录核对；未将本轮检查当作对所有传感结论的独立复算'),
'LauClerk2018':('https://www.nature.com/articles/s41467-018-06477-7','正式记录及摘要：噪声、相干驱动与homodyne、互易/非互易限制；补 DOI'),
'Langbein2018':('https://journals.aps.org/pra/abstract/10.1103/PhysRevA.98.023805','正式记录及摘要：本征值分裂不直接决定量子受限精度；补 DOI'),
'LoughlinSudhir2024':('https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.132.243601','正式记录及摘要特别讨论自激EP传感器；不笼统归入被动模型；补 DOI'),
'Partanen2019':('https://journals.aps.org/prb/abstract/10.1103/PhysRevB.100.134505','更正为出版版题名Exceptional points in tunable superconducting resonators；补 DOI；本轮未独立核完全部器件数值'),
'Harder2018':('https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevLett.121.137203/fulltext','正式全文首页和记录；耗散磁振子耦合确有其文，未将几何差异当作直接器件映射')}
keys=re.findall(r'@\w+\{([^,]+)',(stage/'refs.bib').read_text());assert set(keys)==set(primary)
audit=out/'iteration-03-citation-audit.tsv'
with audit.open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['citation_key','primary_source','verified_scope_and_action']);w.writerows((k,*primary[k]) for k in keys)
report='''第三轮迭代记录（2026-11-29）

目标：核心贡献定位、关键引用真实性、结论与证明范围一致性。本轮完成后停止，未经用户确认不进入第四轮。

检查范围
refs.bib有30条记录，修订后正文引用29条；本轮在出版社、arXiv或作者机构页面直接找到29条的记录。Science综述MiriAlu2019主站访问失败，保留并在核查表标明未直接核实。找到记录并不等于逐式验证全文；逐项核查层级及链接见iteration-03-citation-audit.tsv。
最近邻重点选读：Sanz等arXiv:1503.01369不变子空间及Bloch方程；Mastiukova arXiv:2609.13496补充材料XV.2；Ghosh/Bhattacharya arXiv:2603.22130第IV节；Moro等正式摘要及作者原文。检索不是穷尽查新，不能证明没有任何其他相近成果。

本轮发现及修复
1. 引用元数据混用预印本与正式出版版本。更正Wilkey2023、Partanen2019和Sharaf2018的正式题名；Sharaf2018删除不在正式作者列表中的Sara Darbari。Sanz2015保持内部引用键，改用出版社引用的2016年、正式书名、丛书、127--142页、编辑和章节DOI。为16条关键记录补DOI，另Sanz条目有章节DOI。
2. 原引言把多篇不同问题的论文并列支持“记忆创造新EP”，不够精确。区分伪模/HEOM、延迟反馈、反应坐标及NMQSD的系数与读出特征；把超导实验明确为Liouvillian EP。Ali2026记录真实，但移出这个支持性引文组，保留bib条目。
3. 新颖性边界不够清晰。一般不变子空间/高阶递推与Jordan分数幂分裂是已有方法；明确已有晶格工作同时展示平方根极点分裂和O(1/r)有限时间变化。重新定位为所述洛伦兹嵌入类的TA0扰动、二阶系数、储库区别、校准及一致响应/QFI界。不再使用“此前缺失”作为已证明的全局首次性判断。
4. 摘要把T直接称为第一时间矩，与正文εT=∫tK(t)dt不一致。改为scaled first time moment，写明定义。
5. 摘要把单相关时间结论简称为由Markovian data决定，易误读为仅由A0决定。明确还需储库诱导损耗S与已知相关时间。
6. 补上被动二模EP必有Im(z0)<0的短论证，使κ1=0与tr(NT)=0的等价条件完整。
7. 有限第一矩不等于完整解析性。明确完整解析展开/二阶公式使用有限洛伦兹嵌入条件；对幂律尾巴的说法限定为非振荡尾，不对任意阈值位置下结论。
8. 模式基变换不等于固定端口器件等价。注明Hamiltonian、输入及读出须同时变换。
9. 新发现：仅凭极点不能识别整个记忆矩阵。构造E3的两个储库，S相同、T=3I/4±σy/4不同，但完整特征多项式完全一致。用Nσy+σyN=0给出正文行列式恒等式证明；独立数值检查的最大相对行列式偏差约9.97e-16。把“memory anisotropy itself measurable”改为可推断指定收缩tr(NT)，且要求其余参数校准及相关极点可观测。
10. 局部交叉明确Δ2非零及归一化一致估计要求远离零；对称性命题明确二模范围。噪声引文区分被动模型与自激模型，避免借不同模型的结论扩大适用范围。

验证
208项已有数值/代数检查通过，第二轮5项回归测试通过，新增等谱例子的独立数值检查通过。计算代码除新增identifiability_check.py外不变；第二轮1600次Monte Carlo本轮未重复运行，未把旧结果计为新模拟。
BibTeX重新生成，正文29个引用键均有对应条目。pdflatex重编译，最终13页，无未解析引用、LaTeX错误或overfull警告。BibTeX有样式控制警告，PDF书签仍有数学命令的hyperref警告，不影响本轮正文引用解析。检查修改页与全篇缩略图，无明显布局问题。
当前环境没有Matplotlib：原有绘图块未运行，保留原图；数值检查完整执行。Lean内核验证本轮未重跑。

再检查后仍未解决
A. 检索不是穷尽性新颖性证明；若要主张首创或选择高门槛期刊，应继续与更广泛的结构化谱微扰、系统辨识工作逐式比较。
B. Science综述主站本轮无法直接访问；部分实验文献只有出版记录/摘要核查，未逐个核完所有器件数字。
C. 实际噪声、全局初始化、探测器带宽和总入射光子成本仍需验证；本轮未把第二轮局部模拟升级为实验可行性证明。
D. 形式化验证仍有原文声明的覆盖缺口；本轮新增等谱恒等式只有手推和数值核查，未作Lean形式化。
E. 作者、单位、致谢待作者提供；中文稿未同步。

建议第四轮（需用户确认）：聚焦定理假设、边界情形与附录证明链，包括多模推广、极点可观测性及一致常数的参数依赖。
'''
(out/'iteration-03-report.txt').write_text(report)
for a,b in [('paper.pdf','paper-iteration-03.pdf'),('paper.tex','paper-iteration-03.tex')]:shutil.copy2(stage/a,out/b)
shutil.copy2(audit,stage/'CITATION_AUDIT_ROUND3.tsv');shutil.copy2(out/'iteration-03-report.txt',stage/'ROUND3_REPORT.txt')
readme='''Iteration 3 source package
Install NumPy and Matplotlib for the original figure-generation scripts. The new identifiability check requires NumPy only.
Run:
  python3 code/identifiability_check.py
  python3 code/test_round2.py
  python3 code/proof_checks.py
  python3 code/verify_all.py
  python3 code/extensions.py
  python3 code/noise_sensing.py
  python3 code/robustness.py
To repeat the second-round simulations (not rerun during round 3):
  python3 code/ringdown_validation.py
  python3 code/counterrotating_validation.py
Build with pdflatex, bibtex, pdflatex, pdflatex. REVTeX and standard AMS packages are needed.
The package contains source, existing figure PDFs and numerical JSON reports. It excludes the Lean dependency tree and does not claim a fresh Lean kernel audit. See the citation audit for primary-source URLs and per-reference verification scope.
'''
(stage/'ROUND3_REPRODUCIBILITY.txt').write_text(readme)
changes=['paper.tex','paper.pdf','refs.bib','paper.bbl'];new=['code/identifiability_check.py','results/identifiability_check.json','CITATION_AUDIT_ROUND3.tsv','ROUND3_REPORT.txt','ROUND3_REPRODUCIBILITY.txt']
diff=''
for name in ['paper.tex','refs.bib']:
 diff+=''.join(difflib.unified_diff((src/name).read_text().splitlines(True),(stage/name).read_text().splitlines(True),fromfile='before/'+name,tofile='after/'+name))
(out/'iteration-03-changes.patch').write_text(diff)
with zipfile.ZipFile(out/'paper-iteration-03-source.zip','w',zipfile.ZIP_DEFLATED) as z:
 for f in ['paper.tex','paper.bbl','refs.bib','ROUND3_REPRODUCIBILITY.txt','CITATION_AUDIT_ROUND3.tsv','ROUND3_REPORT.txt']:z.write(stage/f,f)
 for folder,pattern in [('code','*.py'),('results','*.json'),('figures','*.pdf')]:
  for f in (stage/folder).glob(pattern):z.write(f,str(f.relative_to(stage)))
if '--publish' in sys.argv:
 for name,h in json.loads((stage/'baseline-sha256.json').read_text()).items():assert hashlib.sha256((src/name).read_bytes()).hexdigest()==h,'Source changed: '+name
 for name in new:assert not (src/name).exists(),'New file conflict: '+name
 backup=src/'archive/iteration-03-before-2026-11-29';backup.mkdir(parents=True,exist_ok=False)
 for name in changes:
  (backup/name).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/name,backup/name)
 for name in changes+new:shutil.copy2(stage/name,src/name)
 for name in changes+new:assert (src/name).read_bytes()==(stage/name).read_bytes()
 print('Published and verified',len(changes+new),'files. Backup:',backup)
else:print('Prepared outputs and per-reference evidence audit.')
