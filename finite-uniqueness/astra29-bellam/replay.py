"""Local replay of the old economic checks in a fresh folder. No published log is used."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

BASE=Path(__file__).resolve().parent
LAB=BASE.parent/"bellam-three-cost-welfare"/"unified-k"
SOURCES=LAB/"wave3"/"teamB_localization"
ACTIVE=LAB/"general-lab"/"uniform-activation"
DROP=LAB/"all-finite-active-replay"/"verify_order_split_all_finite.cpp"
PY=["terminal","low_tail","tail","prefix_cap","split_joint","uniform","wide"]
CPP=["first_global","top_floor","decline"]
def record(p):
    data=p.read_bytes()
    print(hashlib.sha256(data).hexdigest(),p.relative_to(LAB),flush=True)
    return data.decode()

def directed(source):
    # Keep each economic predicate. Replace its arithmetic, including the padded log.
    start=source.index("I exp1(I x)")
    end=source.index("I sq(I a)")
    code='#include "interval.hpp"\n'+source[start:end]
    code+='I pos(I a){return pospart(a);}\nI logR(I a,I r){return logI(1+a/r);}\n'
    code+=source[source.index("I integral(I a,I r)"):]
    code=code.replace("int main(){","int main(){envcheck();")
    return code

def replay(alloc):
    assert __debug__
    bucket=BASE/"scratch"
    bucket.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=bucket,prefix="economics-") as folder:
        dst=Path(folder)
        env=dict(os.environ,TMPDIR=folder,PYTHONDONTWRITEBYTECODE="1")
        def run(*args,show=False):
            ans=subprocess.run(list(map(str,args)),env=env,cwd=folder,check=True,
                               text=True,stdout=None if show else subprocess.PIPE)
            if not show:
                print(ans.stdout,end="",flush=True)
                assert "PASS" in ans.stdout
                return ans.stdout.split()
        def build(p,std="-std=c++20"):
            exe=p.with_suffix("")
            subprocess.run([env.get("CXX","c++"),std,"-O3","-fno-fast-math",
                            "-ffp-contract=off","-I",str(BASE),str(p),"-o",str(exe)],
                           cwd=folder,env=env,check=True)
            return exe
        if alloc:
            for name in ["run.py","cover.cpp","arith.h","lowgain.h"]:
                p=ACTIVE/name
                record(p)
                shutil.copy(p,dst)
            assert not (dst/"results.json").exists()
            run(sys.executable,"-B","run.py",alloc,show=True)
            run(sys.executable,"-B","run.py","--check")
            (BASE/"logs").mkdir(exist_ok=True)
            shutil.copy(dst/"results.json",BASE/"logs"/"activation.json")
            return
        for label in PY:
            p=SOURCES/("verify_"+label+".py")
            record(p)
            shutil.copy(p,dst)
            run(sys.executable,"-B",p.name)
        for label in CPP:
            p=SOURCES/("verify_"+label+".cpp")
            tmp=dst/p.name
            tmp.write_text(directed(record(p)))
            run(build(tmp))
        record(DROP)
        shutil.copy(DROP,dst)
        exe=build(dst/DROP.name,'-std=c++17')
        total=0
        for i in range(30):
            status,j,n=run(exe,i)
            assert status=="PASS" and int(j)==i
            total+=int(n)
        print("PASS first drop",total,"nodes, 30 slices")
if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--activation",type=int,default=0)
    args=parser.parse_args()
    if args.activation<0 or not __debug__:raise ValueError("invalid parameters")
    replay(args.activation)
