#!/usr/bin/env python3
"""Read-only witness checker for the two provenance-recovery octants.

Validates direct producer run segments. This is not itself a mathematical
search, and archived historical summaries are never accepted by this tool.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re

B=1<<36
low,high=B//125,B//32
h=[low+(high-low)*i//8 for i in range(9)]
s=[B//37]+[B*j//256 for j in (14,18,22,27,39)]+[9*B//32]
source_keys={
    'first_hazard_slices_octants':'4912bf062baac0291b8f637eda5ff871523aaa386107f55b17be482b60d997b5',
    'first_hazard_capped_switch_slices':'efa7a65ff83fccea5c620d2bc87537961ca7c5fdbd0f57be843e79f7d7754aff'}
binary_keys={
    'first_hazard_slices_octants':'6cf3fd1f2175a2b823488361e19e0f855a3e42457cf1f89bf3e456ea80665678',
    'first_hazard_capped_switch_slices':'72249a0182ab0a199d625e3ce455147c7b10e01b4cd1ec77048e61d23a78e1e9'}
saved={
    'first_hazard_slices_octants':'verify_first_hazard_octants.cpp',
    'first_hazard_capped_switch_slices':'verify_first_hazard_capped_switch_slices.cpp'}

def hash_file(f,normalize=False):
    data=f.read_bytes()
    return sha256(data.rstrip(b'\n')+b'\n' if normalize else data).hexdigest()

def inspect_run(root,raw,j,b=None):
    capped=b is not None
    binary='first_hazard_capped_switch_slices' if capped else 'first_hazard_slices_octants'
    path=raw/'switch-slices-v1'/f'octant{j}-slab{b}.log' if capped else raw/f'octant{j}.log'
    if not path.is_file():
        return None
    src=next((p for p in (root/(binary+'.cpp'),root/saved[binary]) if p.is_file()),None)
    assert src and hash_file(src,True)==source_keys[binary]
    if (root/binary).is_file():
        assert hash_file(root/binary)==binary_keys[binary]
    expected_root=f'OCTANT {j} SWITCH-SLAB {b} bounds [{h[j]},{h[j+1]}]'+f' [{low},{15*B//64}]'*5+f' [{s[b]},{s[b+1]}]' if capped else ''
    if capped:
        assert h[j+1]<=B//36 and 15*B%64==0
    expected_args=['0','0',str(j)]+([str(b)] if capped else [])
    proof=re.compile(r'(?:CAPPED )?OUTER PASS cell=0 part=0 calls=(\d+) depth=(\d+) mu=\d+ act=\d+ LP=\d+ sq=\d+ shift=\d+ inner=0 mass=\d+')
    re_exit=re.compile(r'EXIT (\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ) STATUS 0')
    re_start=re.compile(r'START (\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ) (.+)')
    lines=path.read_text().splitlines()
    starts=[i for i,v in enumerate(lines) if v.startswith('START ')]
    hits=[]
    for idx,i in enumerate(starts):
        end=starts[idx+1] if idx+1<len(starts) else len(lines)
        start_match=re_start.fullmatch(lines[i].rstrip())
        if not start_match:
            continue
        args=start_match[2].split()
        if not args or Path(args[0]).name!=binary or args[1:]!=expected_args:
            continue
        seg=lines[i+1:end]
        if capped and seg.count(expected_root)!=1:
            continue
        terms=[k for k,line in enumerate(seg) if proof.fullmatch(line) and line.startswith('CAPPED ' if capped else 'OUTER ')]
        exits=[k for k,line in enumerate(seg) if re_exit.fullmatch(line)]
        if len(terms)!=1 or len(exits)!=1 or terms[0]+1!=exits[0]:
            continue
        t=proof.fullmatch(seg[terms[0]])
        e=re_exit.fullmatch(seg[exits[0]])
        if e[1]<start_match[1] or int(t[1])<=0 or int(t[2])<0:
            continue
        hits.append(dict(octant=j,slab=b,start=start_match[1],end=e[1],calls=int(t[1]),depth=int(t[2]),
                         source=source_keys[binary],binary=binary_keys[binary],
                         log=path.relative_to(raw).as_posix(),witness=seg[terms[0]],
                         root=expected_root if capped else
                         f'[{h[j]},{h[j+1]}]'+f' [{low},{B//4}]'*5+f' [{s[0]},{s[-1]}]'))
    if not hits:
        return None
    # Multiple full clean executions can only add provenance; select the first.
    return hits[0]

def scan(root):
    log=root/'logs' if (root/'logs').is_dir() else root/'recovery-logs'
    result={}
    for j in (1,5):
        full=inspect_run(root,log,j)
        slices=[inspect_run(root,log,j,b) for b in range(6)]
        if all(slices):
            result[j]={'mode':'capped','records':slices}
        elif full:
            result[j]={'mode':'uncapped','records':[full]}
        else:
            result[j]={'mode':None,'records':[r for r in slices if r]}
    result[6]={'mode':'uncapped','records':[r for r in [inspect_run(root,log,6)] if r]}
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('root',nargs='?',type=Path,default=Path(__file__).resolve().parent)
    p.add_argument('--require-complete',action='store_true')
    a=p.parse_args()
    assert __debug__
    result=scan(a.root)
    print(json.dumps(result,indent=2))
    if a.require_complete:
        assert all(result[j]['mode'] and result[j]['records'] for j in (1,5,6)), 'missing fresh proof route'
