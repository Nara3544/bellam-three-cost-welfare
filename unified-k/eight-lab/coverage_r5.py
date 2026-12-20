"""Check index coverage of recorded proofs, without replaying arithmetic."""
import json
from itertools import product
from pathlib import Path
import sys
here=Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).resolve().parent
def read(name):
    d=json.loads((here/name).read_text())
    assert (d['r'],d['k'],d['t'],d['total_positive'])==(5,454362,100000,7)
    return d
if not __debug__: raise RuntimeError("enable assertions")
suffix=(5,4,3)
h=read('halves_results.json')
assert h['requested_suffix_pass'] and h['split_axis']==0 and h['split_at']=='1/2'
assert {(v['side'],tuple(v['control'])) for v in h['local_controls']
        if v['requested_slice_pass_contribution'] and v['status'] in ('PASS','PASS_BY_CONVEXITY')}==set(product('LR',[(i,)+suffix for i in range(7)]))
required={c for c in product(range(7),range(6),range(5),range(4)) if c[1:]!=suffix}
for name in ('stream_full_r5.json','stream_remaining.json'):
    if not (here/name).exists(): continue
    d=read(name)
    passed={tuple(v['control']) for v in d['slice_results'] if v['status']=='PASS' and v['full_cube_pass_contribution']}
    print(name,len(required & passed),'new controls')
    required-=passed
print('missing',len(required))
if required: raise SystemExit(1)
print('PASS index coverage only')
