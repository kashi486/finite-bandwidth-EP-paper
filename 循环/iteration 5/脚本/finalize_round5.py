from pathlib import Path
import shutil,zipfile,difflib,hashlib,csv,json
root=Path('/Users/kashi/Documents/Codex/2026-11-26/zhe');stage=root/'work/iteration-05';src=Path('/Users/kashi/finite-bandwidth-EP-paper');out=root/'outputs';arc=src/'循环';backup=src/'archive/iteration-05-before-2026-11-29'
assert (src/'paper.tex').read_bytes()==(stage/'paper.tex').read_bytes()
report=(stage/'iteration-report.txt').read_text()
needle='三、尚未解决或本轮未重新验证的内容'
note='''编译环境补充记录：更新原项目后，原目录自动触发XeTeX单次编译，随后在原目录直接重复XeTeX/pdfTeX也出现引用告警，原因尚未查明；相同源码在隔离工作目录完成BibTeX和多遍pdfTeX后无未解析引用或overfull。最终交付PDF、原项目paper.pdf和“循环/当前版本/paper.pdf”均采用该隔离目录验证结果，并以逐字节校验确认一致。没有以原目录编译进程的退出码代替引用完整性检查。原目录尝试的日志保留在“循环/过程文件/iteration-05/”供追溯。\n\n'''
assert note not in report;report=report.replace(needle,note+needle)
for name in ['iteration-report.txt','ROUND5_REPORT.txt']:(stage/name).write_text(report)
shutil.copy2(stage/'paper.pdf',src/'paper.pdf')
shutil.copy2(stage/'ROUND5_REPORT.txt',src/'ROUND5_REPORT.txt')
shutil.copy2(stage/'iteration-report.txt',out/'iteration-05-report.txt')
shutil.copy2(stage/'iteration-report.txt',backup/'iteration-report.txt')
# Update the report inside the already validated source archive without adding duplicate members.
p=out/'paper-iteration-05-source.zip';temporary=out/'round5-source-refresh.zip'
with zipfile.ZipFile(p) as old,zipfile.ZipFile(temporary,'w',zipfile.ZIP_DEFLATED) as new:
 for name in old.namelist():new.writestr(name,report.encode() if name=='ROUND5_REPORT.txt' else old.read(name))
 assert new.testzip() is None
temporary.replace(p)
patch=''
for name in ['paper.tex','README.md']:
 patch+=''.join(difflib.unified_diff((backup/name).read_text().splitlines(True),(stage/name).read_text().splitlines(True),fromfile='before/'+name,tofile='after/'+name))
for name in ['code/calibration_bounds.py','code/test_round5.py','results/calibration_bounds.json','ROUND5_REPRODUCIBILITY.txt','ROUND5_REPORT.txt']:
 patch+=''.join(difflib.unified_diff([],(stage/name).read_text().splitlines(True),fromfile='/dev/null',tofile='after/'+name))
(out/'iteration-05-changes.patch').write_text(patch)
for p in out.glob('*05*'):
 if p.is_file():shutil.copy2(p,arc/'交付文件'/p.name)
for p in stage.rglob('*'):
 if p.is_file():
  dest=arc/'过程文件/iteration-05'/p.relative_to(stage);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
shutil.copy2(root/'work/finalize_round5.py',arc/'过程文件/finalize_round5.py')
shutil.copy2(stage/'paper.pdf',arc/'当前版本/paper.pdf')
shutil.copy2(stage/'iteration-report.txt',arc/'当前版本/第五轮迭代报告.txt')
shutil.copy2(out/'paper-iteration-05-source.zip',arc/'当前版本/source.zip')
shutil.copy2(backup/'iteration-report.txt',arc/'修改前备份'/backup.name/'iteration-report.txt')
rows=[]
for p in sorted(arc.rglob('*')):
 if p.is_file() and p.name!='文件清单.tsv':rows.append([str(p.relative_to(arc)),p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest()])
with (arc/'文件清单.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['相对路径','字节数','SHA256']);w.writerows(rows)
for relative,size,digest in rows:
 p=arc/relative;assert p.stat().st_size==size and hashlib.sha256(p.read_bytes()).hexdigest()==digest
assert (src/'paper.pdf').read_bytes()==(stage/'paper.pdf').read_bytes()==(arc/'当前版本/paper.pdf').read_bytes()
print(json.dumps({'archive_files':len(rows)+1,'hashes_verified':True,'main_and_archived_pdfs_match_verified_build':True},ensure_ascii=False))
