from pathlib import Path
import shutil,hashlib,json,difflib,zipfile,sys,csv
root=Path('/Users/kashi/Documents/Codex/2026-11-26/zhe');stage=root/'work/iteration-06';src=Path('/Users/kashi/finite-bandwidth-EP-paper');out=root/'outputs';out.mkdir(exist_ok=True)
old=['paper.tex','paper.pdf','paper.bbl','refs.bib','README.md']
new=['code/output_qfi.py','code/drift_validation.py','code/validate_output_qfi.py','code/validate_colored_output.py','code/test_round6.py','results/output_qfi.json','results/colored_output_qfi.json','results/drift_validation.json','ROUND6_REPRODUCIBILITY.txt','ROUND6_REPORT.txt']
shutil.copy2(stage/'iteration-report.txt',stage/'ROUND6_REPORT.txt')
for a,b in [('paper.pdf','paper-iteration-06.pdf'),('paper.tex','paper-iteration-06.tex'),('iteration-report.txt','iteration-06-report.txt'),('results/output_qfi.json','iteration-06-output-qfi.json'),('results/colored_output_qfi.json','iteration-06-colored-output-qfi.json'),('results/drift_validation.json','iteration-06-drift-validation.json')]:shutil.copy2(stage/a,out/b)
audit=[['引用键','核查来源','核查内容与用途'],
 ['Gammelmark2014','https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.112.170401','APS正式题名、作者、期刊、年份、DOI；连续输出的双侧主方程背景，不将其联合态QFI冒充可测端口QFI。'],
 ['Yang2023','https://journals.aps.org/prx/abstract/10.1103/PhysRevX.13.031012 ; https://arxiv.org/html/2209.08777v3','正式题名、作者、期刊、DOI及作者全文；发射场QFI与系统—场联合态QFI的区别，有限时间场保真度方法。'],
 ['Yang2026','https://arxiv.org/abs/2504.12400','作者最终版本记录列出PRL136,070802(2026)及DOI10.1103/ltfw-4fwn；隐藏环境下的连续传感精度背景。APS页面工具未读取成功，以作者最终版本记录核实；未采用旧式数字DOI链接。']]
with (out/'iteration-06-citation-audit.tsv').open('w',newline='') as f:csv.writer(f,delimiter='\t').writerows(audit)
patch=''
for name in ['paper.tex','README.md','refs.bib']:
 patch+=''.join(difflib.unified_diff((src/name).read_text().splitlines(True),(stage/name).read_text().splitlines(True),fromfile='before/'+name,tofile='after/'+name))
for name in new:
 patch+=''.join(difflib.unified_diff([],(stage/name).read_text().splitlines(True),fromfile='/dev/null',tofile='after/'+name))
(out/'iteration-06-changes.patch').write_text(patch)
with zipfile.ZipFile(out/'paper-iteration-06-source.zip','w',zipfile.ZIP_DEFLATED) as z:
 for name in ['paper.tex','paper.bbl','refs.bib','README.md','requirements.txt','ROUND2_REPRODUCIBILITY.txt','ROUND3_REPRODUCIBILITY.txt','ROUND4_REPRODUCIBILITY.txt','ROUND5_REPRODUCIBILITY.txt','ROUND6_REPRODUCIBILITY.txt','ROUND6_REPORT.txt']:z.write(stage/name,name)
 for folder,pattern in [('code','*.py'),('results','*.json'),('figures','*.pdf')]:
  for f in sorted((stage/folder).glob(pattern)):z.write(f,str(f.relative_to(stage)))
 for f in sorted((src/'lean').iterdir()):
  if f.is_file() and (f.suffix in ['.lean','.json','.md','.toml'] or f.name=='lean-toolchain'):z.write(f,'lean-source/'+f.name)
 for f in sorted((src/'lean/FbepProofs').rglob('*.lean')):z.write(f,'lean-source/'+str(f.relative_to(src/'lean')))
 z.write(out/'iteration-06-citation-audit.tsv','iteration-06-citation-audit.tsv')
 assert z.testzip() is None
if '--publish' not in sys.argv:
 print('Prepared round-six outputs, report, citation audit, patch and reproducible source archive.');sys.exit()
for name,h in json.loads((stage/'baseline-sha256.json').read_text()).items():assert hashlib.sha256((src/name).read_bytes()).hexdigest()==h,'Source changed: '+name
for name in new:assert not (src/name).exists(),'New file conflict: '+name
backup=src/'archive/iteration-06-before-2026-11-29';backup.mkdir(parents=True,exist_ok=False)
for name in old:
 (backup/name).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/name,backup/name)
for name in old+new:
 (src/name).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(stage/name,src/name)
 assert (src/name).read_bytes()==(stage/name).read_bytes()
shutil.copy2(stage/'iteration-report.txt',backup/'iteration-report.txt')
arc=src/'循环'
for p in out.iterdir():
 if p.is_file() and ('iteration-06' in p.name):shutil.copy2(p,arc/'交付文件'/p.name)
for p in stage.rglob('*'):
 if p.is_file():
  dest=arc/'过程文件/iteration-06'/p.relative_to(stage);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
for name in ['revise_round6.py','run_round6_numerics.py','publish_round6.py']:
 shutil.copy2(root/'work'/name,arc/'过程文件'/name)
for p in backup.rglob('*'):
 if p.is_file():
  dest=arc/'修改前备份'/backup.name/p.relative_to(backup);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
for name in ['paper.pdf','paper.tex','refs.bib']:shutil.copy2(stage/name,arc/'当前版本'/name)
shutil.copy2(out/'paper-iteration-06-source.zip',arc/'当前版本/source.zip')
shutil.copy2(stage/'iteration-report.txt',arc/'当前版本/第六轮迭代报告.txt')
(arc/'目录说明.txt').write_text('''本聊天生成文件归档\n更新日期：2026-11-29\n\n当前版本/：第六轮后的最新英文论文、LaTeX、参考文献、完整源码包及第六轮报告。第五轮报告保留供追溯。中文稿尚未同步。\n交付文件/：第一至第六轮及参考文献定向更新的交付稿、报告、补丁、计算JSON、引文核查与源码包。\n过程文件/：各轮快照、脚本、计算结果、编译日志和页面检查图。过程脚本保留原工作路径；可移植复现请使用当前版本/source.zip内的说明。\n修改前备份/：各轮修改之前的文件。\n文件清单.tsv：所有归档文件（清单本身除外）的相对路径、字节数和SHA-256。\n\n以复制方式整理，原项目和原聊天工作目录保留。第六轮完成参数化验证，没有实际器件实测数据；尚未开始第七轮。\n''')
rows=[]
for p in sorted(arc.rglob('*')):
 if p.is_file() and p.name!='文件清单.tsv':rows.append([str(p.relative_to(arc)),p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest()])
with (arc/'文件清单.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['相对路径','字节数','SHA256']);w.writerows(rows)
for relative,size,digest in rows:
 p=arc/relative;assert p.stat().st_size==size and hashlib.sha256(p.read_bytes()).hexdigest()==digest
print(json.dumps({'published_files':len(old+new),'archive_files':len(rows)+1,'backup':str(backup),'hashes_verified':True},ensure_ascii=False))
