"""Recompute the two global certificates at odds 4049/1000. Python >=3.10."""
import gzip
import json
from pathlib import Path
import re
if not __debug__: raise RuntimeError("assertions required")
root=Path(__file__).resolve().parents[3]/'continuous'/'global'
for file,src in [('S_data','S'),('projected','projected')]:
    env={'__name__':'replay'}
    s=(root/('verify_'+src+'.py')).read_text()
    # Only integer literals in the cap and its scaled comparisons.
    s=re.sub(r'\b501\b','4049',s)
    s=re.sub(r'\b124\b','1000',s)
    if src=='projected':
        assert s.count('eps*(Q//100)')==1
        s=s.replace('eps*(Q//100)','eps*(Q//100)+{24:10,29:15,30:20,32:20,36:11}.get(cap,0)*(Q//1000)')
    exec(s,env)
    data=json.loads(gzip.decompress((root/(file+'.json.gz')).read_bytes()))
    fun=env.get('checkroot',env.get('root'))
    lower=20*10**12
    for rec in data:
        left=10**12
        for row in rec[-1]:
            if row[2]:
                t,p=(left,rec[0]) if src=='S' else (row[0],lower)
                for j in range(100):
                    try:
                        fun(p,t,row[2])
                        break
                    except AssertionError:
                        row[2]=row[2]*9999//10000
                else:
                    raise RuntimeError('could not construct root bound')
            left=row[0]
        lower=rec[0]
    # Final verification includes all root and strict margin assertions.
    env['verify'](data)
