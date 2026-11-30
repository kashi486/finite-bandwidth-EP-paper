import ast, sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path('work/iteration-01/code').resolve()))
from fbep import common_aux
from checks import Checker
p=Path('work/iteration-01/code/robustness.py')
s=p.read_text().split('# ------------------------------------------------------------ R4 ring-down conditioning (full model)')[1].split('# ------------------------------------------------------------ R5')[0]
nodes=ast.parse(s).body
ns={'np':np,'m1':common_aux(),'ck':Checker('ringdown-window'),'out':{}}
cut=next(i for i,n in enumerate(nodes) if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='kp' for t in n.targets))
exec(compile(ast.Module(body=nodes[:cut],type_ignores=[]),str(p),'exec'),ns)
orig=ns['_model']
def checked(th,t):
    assert t[0]>=20/(ns['r']/2), 'Fisher information uses data before the validated slow-tail window'
    return orig(th,t)
ns['_model']=checked
exec(compile(ast.Module(body=nodes[cut:],type_ignores=[]),str(p),'exec'),ns)
print(ns['out']['R4_ringdown'])
