from pathlib import Path
import csv,json,hashlib,shutil,difflib,zipfile,sys
root=Path('/Users/kashi/Documents/Codex/2026-11-26/zhe');stage=root/'work/reference-update';src=Path('/Users/kashi/finite-bandwidth-EP-paper');out=root/'outputs'
notes='''参考文献定向更新（2026-11-29，不属于第五轮迭代）

新增并在正文引用：
DrummondWalls1980：驱动耗散Kerr腔的基础背景，引用于Kerr与相位噪声附录开头。
正式来源 https://doi.org/10.1088/0305-4470/13/2/034
Kubo1969：随机频率调制和随机线形理论背景，引用于有色相位噪声例子之前。具体公式仍保留本稿推导。
正式来源 https://onlinelibrary.wiley.com/doi/abs/10.1002/9780470143605.ch6
Banchi2015：高斯态保真度与QFI公式来源，引用于QFI附录两条标准事实以及不等温输入的位移项。
正式来源 https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.115.260501

删除：Ali2026在refs.bib中的未使用条目。此前已经不在正文和生成的参考文献列表中。删除理由是当前稿件无需此条，并非认定文献虚假。
保留：Beaudoin2011和其他现有相关条目。未加入仅为未来非线性QFI扩展而建议的Asjad等2023文献。

验证：33个唯一文献条目，正文33个引用键全部匹配；重新运行BibTeX和LaTeX，PDF为14页，无未解析引用或overfull警告；抽查修改段落与参考文献页，排版正常。保留原有样式和书签警告。
数学公式逐项比较未变；计算脚本与数值结果未改，本次没有重跑数值实验。
中文稿未同步。
'''
(out/'reference-update-notes.txt').write_text(notes)
for a,b in [('paper.pdf','paper-references-updated.pdf'),('paper.tex','paper-references-updated.tex'),('refs.bib','refs-updated.bib')]:shutil.copy2(stage/a,out/b)
with (out/'iteration-04-citation-audit.tsv').open() as f:rows=list(csv.reader(f,delimiter='\t'))
rows=[r for r in rows if r[0]!='Ali2026']
rows.extend([
 ['DrummondWalls1980','https://doi.org/10.1088/0305-4470/13/2/034','本次新增：出版社题名、作者、年份、卷和起始页记录；作为Kerr量子光学模型背景，不替代本稿数值验证'],
 ['Kubo1969','https://onlinelibrary.wiley.com/doi/abs/10.1002/9780470143605.ch6','本次新增：出版社章节元数据及随机频率调制主题；公式仍由本稿直接推导'],
 ['Banchi2015','https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.115.260501','本次新增：出版社元数据及高斯保真度/QFI主题；本稿保持真空归一化和现有公式']])
with (out/'citation-audit-updated.tsv').open('w') as f:csv.writer(f,delimiter='\t').writerows(rows)
diff=''
for name in ['paper.tex','refs.bib']:diff+=''.join(difflib.unified_diff((src/name).read_text().splitlines(True),(stage/name).read_text().splitlines(True),fromfile='before/'+name,tofile='after/'+name))
(out/'reference-update.patch').write_text(diff)
with zipfile.ZipFile(out/'paper-references-updated-source.zip','w',zipfile.ZIP_DEFLATED) as z:
 for f in ['paper.tex','paper.bbl','refs.bib']:z.write(stage/f,f)
 z.write(src/'ROUND4_REPRODUCIBILITY.txt','ROUND4_REPRODUCIBILITY.txt')
 for folder,pattern in [('code','*.py'),('results','*.json'),('figures','*.pdf')]:
  for f in (src/folder).glob(pattern):z.write(f,str(f.relative_to(src)))
 z.write(out/'reference-update-notes.txt','reference-update-notes.txt')
 z.write(out/'citation-audit-updated.tsv','citation-audit-updated.tsv')
if '--publish' in sys.argv:
 for name,h in json.loads((stage/'baseline-sha256.json').read_text()).items():assert hashlib.sha256((src/name).read_bytes()).hexdigest()==h,'Source changed: '+name
 backup=src/'archive/references-before-2026-11-29';backup.mkdir(parents=True,exist_ok=False)
 for name in ['paper.tex','paper.pdf','refs.bib','paper.bbl']:
  shutil.copy2(src/name,backup/name);shutil.copy2(stage/name,src/name)
  assert (src/name).read_bytes()==(stage/name).read_bytes()
 shutil.copy2(out/'reference-update-notes.txt',backup/'reference-update-notes.txt')
 print('Published and verified four files. Backup:',backup)
else:print('Prepared updated PDF, bibliography, audit and source package.')
