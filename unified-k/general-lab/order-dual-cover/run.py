#!/usr/bin/env python3
"""Build cover.cpp and replay the cover: run.py [k] [jobs] [seconds per slab]"""
import json, hashlib, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
H = Path(__file__).resolve().parent
k = sys.argv[1] if len(sys.argv) > 1 else '9'
jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 7
secs = sys.argv[3] if len(sys.argv) > 3 else '36000'
tmp = Path(tempfile.mkdtemp()); b = tmp/'cover'
subprocess.run([shutil.which('clang++') or 'g++', '-std=c++17', '-O3', '-ffp-contract=off', '-fno-fast-math',
                '-pthread', str(H/'cover.cpp'), '-o', str(b)], check=True)
def part(p):
    t = time.time()
    r = subprocess.run([str(b), '--k', k, '--threads', '1', '--secs', secs, '--part', str(p), '9'],
                       stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    line = r.stdout.strip().split('\n')[-1]
    print(r.returncode, line, round(time.time()-t), flush=True)
    return {'slab': p, 'exit': r.returncode, 'output': line, 'seconds': round(time.time()-t)}
with ThreadPoolExecutor(jobs) as x: R = sorted(x.map(part, [4, 3, 5, 2, 1, 6, 7, 0, 8]), key=lambda r: r['slab'])
ok = all(r['exit'] == 0 and r['output'].startswith('PASS') for r in R)
if k == '9':
    c = subprocess.run([sys.executable, '-B', str(H/'check.py'), str(b), '1', '8'], capture_output=True, text=True)
    print(c.stdout, c.stderr); ok = ok and c.returncode == 0
if ok:
    (H/f'results-k{k}.json').write_text(json.dumps({'k': int(k), 'status': 'PASS', 'slabs': R,
        'source_sha256': hashlib.sha256((H/'cover.cpp').read_bytes()).hexdigest()}, indent=1)+'\n')
print('PASS' if ok else 'FAIL'); sys.exit(not ok)
