from pathlib import Path
import hashlib,shutil,csv,io,sys,json
base=Path('/Users/kashi/Documents/Codex/2026-11-26/zhe')
project=Path('/Users/kashi/finite-bandwidth-EP-paper')
target=project/'循环'
entries=[]
for source,relative in [(base/'outputs',Path('交付文件')),(base/'work',Path('过程文件'))]:
    entries.extend((p,relative/p.relative_to(source)) for p in sorted(source.rglob('*')) if p.is_file())
for name in ['iteration-01-before-2026-11-29','iteration-02-before-2026-11-29','iteration-03-before-2026-11-29','iteration-04-before-2026-11-29','references-before-2026-11-29']:
    source=project/'archive'/name
    assert source.is_dir(),source
    entries.extend((p,Path('修改前备份')/name/p.relative_to(source)) for p in sorted(source.rglob('*')) if p.is_file())
for name,final in [('paper-references-updated.pdf','paper.pdf'),('paper-references-updated.tex','paper.tex'),('refs-updated.bib','refs.bib'),('paper-references-updated-source.zip','source.zip')]:
    entries.append((base/'outputs'/name,Path('当前版本')/final))
readme='''本聊天生成文件归档
整理日期：2026-11-29

当前版本/
  paper.pdf：第四轮后完成参考文献定向更新的最新英文稿。
  paper.tex、refs.bib：相应源码和参考文献。
  source.zip：最新完整可复现源码包。

交付文件/
  各轮PDF和LaTeX稿、迭代报告、修改补丁、引文核查表及源码包。

过程文件/
  本聊天工作目录的完整副本，包括各轮中间稿、计算脚本、数值结果、编译日志和页面检查图。
  过程脚本保留原工作路径供追溯；复现论文计算请优先使用“当前版本/source.zip”内的说明。

修改前备份/
  第一至第四轮及参考文献定向更新之前保留的原文件。

文件清单.tsv
  归档文件的相对路径、字节数及SHA-256。清单本身不列入自身校验。

文件均以复制方式归档，原项目及原聊天工作目录保留。
'''
if '--copy' not in sys.argv:
    print(json.dumps({'destination':str(target),'copied_files':len(entries),'source_bytes':sum(p.stat().st_size for p,_ in entries),'extra_files':['目录说明.txt','文件清单.tsv']},ensure_ascii=False))
    sys.exit()
target.mkdir(parents=True,exist_ok=True)
# Refuse to replace any existing file with different contents.
for source,relative in entries:
    dest=target/relative
    if dest.exists():assert dest.is_file() and dest.read_bytes()==source.read_bytes(),f'Existing-file conflict: {dest}'
for name,content in [('目录说明.txt',readme)]:
    dest=target/name
    if dest.exists():assert dest.read_text()==content,f'Existing-file conflict: {dest}'
assert not (target/'文件清单.tsv').exists(),'Manifest already exists; review destination before rerunning.'
for source,relative in entries:
    dest=target/relative;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(source,dest)
    assert hashlib.sha256(dest.read_bytes()).digest()==hashlib.sha256(source.read_bytes()).digest(),dest
(target/'目录说明.txt').write_text(readme)
rows=[]
for path in sorted(target.rglob('*')):
    if path.is_file():rows.append([str(path.relative_to(target)),path.stat().st_size,hashlib.sha256(path.read_bytes()).hexdigest()])
with (target/'文件清单.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['相对路径','字节数','SHA256']);w.writerows(rows)
for relative,size,digest in rows:
    path=target/relative;assert path.stat().st_size==size and hashlib.sha256(path.read_bytes()).hexdigest()==digest
print(json.dumps({'destination':str(target),'files':len(rows)+1,'verified_files':len(rows),'copied_source_files':len(entries),'bytes':sum(r[1] for r in rows)},ensure_ascii=False))
