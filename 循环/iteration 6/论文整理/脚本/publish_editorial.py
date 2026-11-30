from pathlib import Path
import shutil,json,hashlib,zipfile,difflib,csv,sys,re
root=Path('/Users/kashi/Documents/Codex/2026-11-26/zhe');stage=root/'work/editorial';src=Path('/Users/kashi/finite-bandwidth-EP-paper');out=root/'outputs';arc=src/'循环'
old=['paper.tex','paper.pdf','paper.bbl','README.md'];new=['EDITORIAL_NOTES.txt']
p=stage/'README.md';s=p.read_text();marker='\n## 第六轮之后的写作整理'
if marker not in s:s+='''\n## 第六轮之后的写作整理（2026-11-29）\n\n当前英文稿按模型、精确慢约化、判别式、记忆投影判据、EP恢复和传感后果组织。正文精简，完整证明、物理修正及实验/统计验证按依赖移入四组附录。63个显示公式和36条参考文献保留，计算代码及数据未改。整理说明见EDITORIAL_NOTES.txt。此次不计作第七轮；中文稿尚未同步。\n'''
p.write_text(s)
for a,b in [('paper.tex','paper-edited.tex'),('paper.pdf','paper-edited.pdf'),('EDITORIAL_NOTES.txt','editorial-notes.txt')]:shutil.copy2(stage/a,out/b)
patch=''
for name in ['paper.tex','README.md']:patch+=''.join(difflib.unified_diff((src/name).read_text().splitlines(True),(stage/name).read_text().splitlines(True),fromfile='before/'+name,tofile='after/'+name))
(out/'editorial-changes.patch').write_text(patch)
with zipfile.ZipFile(out/'paper-edited-source.zip','w',zipfile.ZIP_DEFLATED) as z:
 for name in ['paper.tex','paper.bbl','refs.bib','README.md','requirements.txt','EDITORIAL_NOTES.txt']:z.write(stage/name,name)
 for p in src.glob('ROUND*_REPRODUCIBILITY.txt'):z.write(p,p.name)
 for folder,pat in [('code','*.py'),('results','*.json'),('figures','*.pdf')]:
  for p in (stage/folder).glob(pat):z.write(p,str(p.relative_to(stage)))
 for p in (src/'lean').iterdir():
  if p.is_file() and (p.suffix in ['.lean','.json','.md','.toml'] or p.name=='lean-toolchain'):z.write(p,'lean-source/'+p.name)
 for p in (src/'lean/FbepProofs').glob('*.lean'):z.write(p,'lean-source/FbepProofs/'+p.name)
 assert z.testzip() is None
if '--publish' not in sys.argv:print('Prepared editorial PDF, LaTeX, notes, patch and complete source.');sys.exit()
for name,digest in json.loads((stage/'baseline-sha256.json').read_text()).items():assert hashlib.sha256((src/name).read_bytes()).hexdigest()==digest,name
assert not (src/'EDITORIAL_NOTES.txt').exists()
backup=src/'archive/editorial-before-2026-11-29';backup.mkdir(exist_ok=False)
for name in old+['refs.bib']:shutil.copy2(src/name,backup/name)
for name in old+new:shutil.copy2(stage/name,src/name)
for name in ['paper-edited.pdf','paper-edited.tex','paper-edited-source.zip','editorial-notes.txt','editorial-changes.patch']:shutil.copy2(out/name,arc/'交付文件'/name)
for p in stage.rglob('*'):
 if p.is_file():
  dest=arc/'过程文件/editorial'/p.relative_to(stage);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
for name in ['edit_narrative.py','publish_editorial.py']:shutil.copy2(root/'work'/name,arc/'过程文件'/name)
for p in backup.iterdir():
 dest=arc/'修改前备份'/backup.name/p.name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
for name in ['paper.pdf','paper.tex','refs.bib']:shutil.copy2(stage/name,arc/'当前版本'/name)
shutil.copy2(out/'paper-edited-source.zip',arc/'当前版本/source.zip');shutil.copy2(stage/'EDITORIAL_NOTES.txt',arc/'当前版本/论文整理说明.txt')
p=arc/'目录说明.txt';p.write_text(p.read_text().replace('第六轮后的最新英文论文','第六轮后完成结构与语言整理的最新英文论文')+'\n最新写作整理说明见“当前版本/论文整理说明.txt”；第六轮数据和报告保持独立归档，未开始第七轮。\n')
rows=[]
for p in sorted(arc.rglob('*')):
 if p.is_file() and p.name!='文件清单.tsv':rows.append([str(p.relative_to(arc)),p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest()])
with (arc/'文件清单.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['相对路径','字节数','SHA256']);w.writerows(rows)
for name,size,h in rows:assert hashlib.sha256((arc/name).read_bytes()).hexdigest()==h
print(json.dumps({'backup':str(backup),'published':len(old+new),'archive_files':len(rows)+1,'verified':True},ensure_ascii=False))
