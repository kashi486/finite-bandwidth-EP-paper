from pathlib import Path
import sys
name=sys.argv[1]; p=Path('work/iteration-01/code')/name;s=p.read_text()
if name=='verify_all.py':
 s=s.replace('import matplotlib\n','').replace('matplotlib.use("Agg")\n','').replace('import matplotlib.pyplot as plt\n','')
 s=s.split('# ------------------------------------------------------------ figures')[0]+'\nck.exit()\n'
elif name=='extensions.py':
 a=s.index('# ------------------------------------------------------------ figure\n');b=s.index('# ------------------------------------------------------------ X5:',a);s=s[:a]+s[b:]
elif name=='noise_sensing.py':
 s=s.split('# ------------------------------------------------------------ figure 5')[0]+'\nck.exit()\n'
sys.path.insert(0,str(p.parent.resolve()))
exec(compile(s,str(p),'exec'),{'__file__':str(p.resolve()),'__name__':'__main__'})
