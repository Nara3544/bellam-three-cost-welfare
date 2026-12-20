"""Recompute the three arithmetic batches in a fresh directory."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError('enable assertions')
here = Path(__file__).resolve().parent

def run(script, *args):
    return subprocess.run([sys.executable, '-B', str(here / script), *args], cwd=here).returncode

with tempfile.TemporaryDirectory() as folder:
    for name, flags, code, status, count in [
        ('stream_full_r5', ['--max-slices','599'], 2, 'PARTIAL', 599),
        ('stream_remaining', ['--remaining-r5'], 0, 'PASS_SUBSET', 238),
        ('halves_results', [], 0, 'PASS_SUFFIX', 14),
    ]:
        path = Path(folder) / (name+'.json')
        result = run(name.split('_')[0]+'_certificate.py', *flags, '--output', str(path))
        data = json.loads(path.read_text())
        assert (result, data['status']) == (code, status), (name, result, data['status'])
        if name.startswith('stream'):
            rows = data['slice_results']
            assert all(v['status']=='PASS' and v['full_cube_pass_contribution'] for v in rows)
            assert len({tuple(v['control']) for v in rows}) == count
        else:
            rows = data['local_controls']
        assert len(rows)==count
    if run('coverage_r5.py', folder):
        raise SystemExit('incomplete coverage')
    print('PASS r=5 arithmetic replay')
