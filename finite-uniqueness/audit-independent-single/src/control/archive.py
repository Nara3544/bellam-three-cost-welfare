#!/usr/bin/env python3
"""Create and verify the self-contained archive for Theorems 54 and 55."""
import argparse,hashlib,sys,re,tempfile,subprocess,zipfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
PATH=ROOT/'bellam-continuous.zip'
LABEL='bellam-continuous'
DOCS='KIT GENERAL PROOF GAP AUGMENTED SINGULAR BLOCK TEST'.split()
SCRIPTS='block augmented prefix interval check variation arithmetic'.split()

def digest(data):
    return hashlib.sha256(data).hexdigest()

def tree():
    out={}
    for doc in DOCS:
        name='control/'+doc+'.md'
        text=(ROOT/name).read_text()
        text=re.sub(r'\[([^\]]+)\]\(\.\./(?!logs/)[^\)]+\)',r'\1',text)
        out[name]=text.encode()
    for code in SCRIPTS:
        for key in ('control/'+code+'.py','logs/control_'+code+'.txt'):
            out[key]=(ROOT/key).read_bytes()
    out['README.md']=b'# Bellam\n\n[Start here](control/KIT.md)\n'
    out['SHA256SUMS']=''.join(digest(out[p])+'  '+p+'\n' for p in sorted(out)).encode()
    return {LABEL+'/'+k:v for k,v in out.items()}

def create():
    with zipfile.ZipFile(PATH,'w') as z:
        for key,data in sorted(tree().items()):
            info=zipfile.ZipInfo(key,(2026,12,30,0,0,0))
            info.create_system=3
            info.external_attr=0o100644<<16
            z.writestr(info,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)

def verify(replay=False):
    expected=tree()
    (ROOT/'scratch').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='control-kit-',dir=ROOT/'scratch') as tmp:
        with zipfile.ZipFile(PATH,'r') as z:
            assert not z.testzip() and z.namelist()==sorted(expected)
            for key,v in expected.items():
                assert z.read(key)==v
            z.extractall(tmp)
        base=Path(tmp)/LABEL
        for p in base.rglob('*.md'):
            for link in re.findall(r'\]\(([^)\s]+)\)',p.read_text()):
                assert (p.parent/link).resolve().is_file(),(p,link)
        print('PASS control archive',len(expected),'files',PATH.stat().st_size,'bytes',digest(PATH.read_bytes()))
        if replay:
            for name in SCRIPTS:
                run=subprocess.check_output([sys.executable,'-B','control/'+name+'.py'],cwd=base)
                assert run==(base/('logs/control_'+name+'.txt')).read_bytes()
                print('PASS from ZIP',name,'byte-identical')
            print('PASS all control archive checks')

if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--build',action='store_true')
    ap.add_argument('--replay',action='store_true')
    args=ap.parse_args()
    if args.build:create()
    verify(args.replay)
