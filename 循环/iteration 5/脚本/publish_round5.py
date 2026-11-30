from pathlib import Path
import shutil,hashlib,json,difflib,zipfile,sys,csv
root=Path('/Users/kashi/Documents/Codex/2026-11-26/zhe');stage=root/'work/iteration-05';src=Path('/Users/kashi/finite-bandwidth-EP-paper');out=root/'outputs';out.mkdir(exist_ok=True)
old=['paper.tex','paper.pdf','paper.bbl','README.md']
new=['code/calibration_bounds.py','code/test_round5.py','results/calibration_bounds.json','ROUND5_REPRODUCIBILITY.txt','ROUND5_REPORT.txt']
shutil.copy2(stage/'iteration-report.txt',stage/'ROUND5_REPORT.txt')
for a,b in [('paper.pdf','paper-iteration-05.pdf'),('paper.tex','paper-iteration-05.tex'),('iteration-report.txt','iteration-05-report.txt'),('results/calibration_bounds.json','iteration-05-calibration-bounds.json')]:shutil.copy2(stage/a,out/b)
diff=''
for name in ['paper.tex','README.md']:
 diff+=''.join(difflib.unified_diff((src/name).read_text().splitlines(True),(stage/name).read_text().splitlines(True),fromfile='before/'+name,tofile='after/'+name))
for name in new:
 diff+=''.join(difflib.unified_diff([],(stage/name).read_text().splitlines(True),fromfile='/dev/null',tofile='after/'+name))
(out/'iteration-05-changes.patch').write_text(diff)
with zipfile.ZipFile(out/'paper-iteration-05-source.zip','w',zipfile.ZIP_DEFLATED) as z:
 for f in ['paper.tex','paper.bbl','refs.bib','README.md','requirements.txt','ROUND2_REPRODUCIBILITY.txt','ROUND3_REPRODUCIBILITY.txt','ROUND4_REPRODUCIBILITY.txt','ROUND5_REPRODUCIBILITY.txt','ROUND5_REPORT.txt']:z.write(stage/f,f)
 for folder,pattern in [('code','*.py'),('results','*.json'),('figures','*.pdf')]:
  for f in sorted((stage/folder).glob(pattern)):z.write(f,str(f.relative_to(stage)))
 for f in sorted((src/'lean').iterdir()):
  if f.is_file() and (f.suffix in ['.lean','.json','.md','.toml'] or f.name=='lean-toolchain'):z.write(f,'lean-source/'+f.name)
 for f in sorted((src/'lean/FbepProofs').rglob('*.lean')):z.write(f,'lean-source/'+str(f.relative_to(src/'lean')))
 z.write(root/'work/run_round5_numerics.py','chat-workspace-tools/run_round5_numerics.py')
 assert z.testzip() is None
if '--publish' not in sys.argv:
 print('Prepared round-5 manuscript, report, patch, numerical data and source archive.');sys.exit()
for name,h in json.loads((stage/'baseline-sha256.json').read_text()).items():assert hashlib.sha256((src/name).read_bytes()).hexdigest()==h,'Source changed: '+name
for name in new:assert not (src/name).exists(),'New file conflict: '+name
backup=src/'archive/iteration-05-before-2026-11-29';backup.mkdir(parents=True,exist_ok=False)
for name in old+['refs.bib']:
 (backup/name).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/name,backup/name)
for name in old+new:
 (src/name).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(stage/name,src/name)
 assert (src/name).read_bytes()==(stage/name).read_bytes()
shutil.copy2(stage/'iteration-report.txt',backup/'iteration-report.txt')
# Keep the user-requested chat archive current, retaining previous iteration files.
target=src/'循环'
for p in out.iterdir():
 if p.is_file():shutil.copy2(p,target/'交付文件'/p.name)
for p in stage.rglob('*'):
 if p.is_file():
  dest=target/'过程文件/iteration-05'/p.relative_to(stage);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
for name in ['revise_round5.py','run_round5_numerics.py','publish_round5.py']:
 shutil.copy2(root/'work'/name,target/'过程文件'/name)
for p in backup.rglob('*'):
 if p.is_file():
  dest=target/'修改前备份'/backup.name/p.relative_to(backup);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
for a,b in [('paper.pdf','paper.pdf'),('paper.tex','paper.tex'),('refs.bib','refs.bib')]:shutil.copy2(stage/a,target/'当前版本'/b)
shutil.copy2(out/'paper-iteration-05-source.zip',target/'当前版本/source.zip')
shutil.copy2(stage/'iteration-report.txt',target/'当前版本/第五轮迭代报告.txt')
(target/'目录说明.txt').write_text('''本聊天生成文件归档\n更新日期：2026-11-29\n\n当前版本/：已完成第五轮迭代的最新英文论文、LaTeX、参考文献、完整源码包与本轮报告。中文稿尚未同步。\n交付文件/：第一至第五轮及参考文献定向更新的交付稿、报告、补丁、数值数据及源码包。\n过程文件/：各轮工作快照、脚本、计算结果、编译日志和页面检查图。过程脚本保留其原工作路径；可移植复现请使用当前版本/source.zip内的说明。\n修改前备份/：各轮修改之前的文件。\n文件清单.tsv：所有归档文件（清单本身除外）的相对路径、字节数和SHA-256。\n\n以复制方式整理，原项目和原聊天工作目录保留。第五轮结束，未开始第六轮。\n''')
rows=[]
for p in sorted(target.rglob('*')):
 if p.is_file() and p.name!='文件清单.tsv':rows.append([str(p.relative_to(target)),p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest()])
with (target/'文件清单.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['相对路径','字节数','SHA256']);w.writerows(rows)
for relative,size,digest in rows:
 p=target/relative;assert p.stat().st_size==size and hashlib.sha256(p.read_bytes()).hexdigest()==digest
print(json.dumps({'published_files':len(old+new),'backup':str(backup),'archive_files':len(rows)+1,'all_archive_hashes_verified':True},ensure_ascii=False))
