"""Compare a second full main proof replay against the current results."""
from pathlib import Path
import sys, re, hashlib

def normalize(path):
    txt=path.read_text()
    txt=re.sub(r' time=[0-9.]+s?$', '', txt,flags=re.M)
    txt=re.sub(r' secs [0-9.]+ (split|PASS)', r' \1',txt)
    return txt

def compare(baseline,other):
    main='activation coarse metric region cone prelude outer adverse finite-7 finite-8 finite-9 zone-0 zone-1 zone-2'.split()
    general=['general-'+s for s in ('trials','closure','top')]
    general+=['general-'+s+'-'+str(i) for s in ('inactive','front') for i in range(4)]
    for families,names in [('family',main),('reduction',general)]:
        h=hashlib.sha256()
        count=0
        for name in names:
            name+='.log'
            a,b=normalize(baseline/name),normalize(other/name)
            if a!=b:raise AssertionError(name)
            h.update((name+'\0'+a+'\0').encode())
            count+=len(a.splitlines())
        print('PASS',families,len(names),'logs',count,'lines, after removing timings',h.hexdigest())

if __name__=='__main__':
    compare(Path(__file__).resolve().parents[1]/'results',Path(sys.argv[1]))

