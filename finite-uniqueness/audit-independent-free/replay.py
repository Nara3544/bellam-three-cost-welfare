#!/usr/bin/env python3
"""Replay and audit the finite/infinite certificate. No external packages."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse, hashlib, os, re, subprocess, time

BASE = Path(__file__).resolve().parent
os.chdir(BASE)
OUT = Path("results")
BUILD = Path(".build")
SCALAR = "activation coarse metric region cone prelude outer adverse".split()

def require(condition, msg):
    if not condition:
        raise ValueError(msg)

def digest():
    h = hashlib.sha256()
    for p in sorted(Path("src").glob("*")) + [Path("compile.sh"), Path("tests/adverse.cpp")]:
        h.update(p.as_posix().encode() + b"\0" + p.read_bytes() + b"\0")
    return h.hexdigest()

def run(prog, *args):
    name = prog + ("-" + str(args[0]) if args else "")
    cmd = [str(BUILD / prog)] + list(map(str,args))
    log = BUILD / (name + ".log")
    print("Running", *cmd, flush=True)
    with log.open("w") as f:
        rc = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT).returncode
    data = log.read_text().splitlines()
    if rc != 0 or not data or "FAIL" in log.read_text():
        raise RuntimeError(f"{name} failed ({rc})\n" + "\n".join(data[-12:]))
    lines = [s for s in data if not s.startswith(("progress ", "node "))]
    (OUT / (name + ".log")).write_text("\n".join(lines) + "\n")
    print("Done", name, lines[-1][:115], flush=True)

def audit():
    files = lambda name: (OUT / (name+".log")).read_text().splitlines()
    require((OUT/"source.sha256").read_text().strip()==digest(),"sources differ from the replay")
    require(len(files("metric"))==8 and len(files("coarse"))==3,"scalar proof")
    require(len(files("prelude"))==2 and files("outer")[-1].startswith("PASS "),"outer")
    require(len(files("cone"))==7 and len(files("adverse"))==2,"cone or buyer row count")
    require(files("region")[-1].startswith("m 200..0 "),"region")
    for p in ["activation","cone","metric","outer","prelude","adverse"]:
        require(files(p)[-1].startswith("PASS "),p)
    ncases = set()
    nodes = splits = nonsplit = local = reached = retries = 0
    for st in range(7,10):
        a = files(f"finite-{st}")
        require(len(a) == 2*len(range(st,200,3)), f"missing rows {st}")
        for j,m in enumerate(range(st,200,3)):
            first, last = a[2*j:2*j+2]
            parts = 3 if m<12 else 1
            require(first.startswith(f"LOCAL positive m={m} parts={parts} upper="),first)
            require(float.fromhex(first.split("margin=")[1]) == 1/256,first)
            require(last.startswith(f"PASS m={m} ") and m not in ncases,last)
            ncases.add(m)
            whole, tail = last.split(" stages ")
            f = dict(v.split("=") for v in whole.split()[1:])
            stages, extra = tail.split(" subdivisionsAfterWideInterval=")
            ss = list(map(int,stages.split()))
            n,s = int(f['n']),int(f['split'])
            require(int(f['fail'])==0 and n==2*s+1 and len(ss)==12 and
                    sum(ss)==s+1 and ss[0]==ss[11]==0 and ss[10]>0,last)
            nodes+=n
            splits+=s
            nonsplit+=sum(ss)
            reached+=ss[10]
            local+=parts**2
            retries+=int(extra.split()[0])
    require(ncases==set(range(7,200)),"coverage")
    nzone=0
    ratios=[]
    for i in range(3):
        (row,)=files(f"zone-{i}")
        require(row.startswith(f"PASS count=200 subrange={i}/3 ") and " errors=0 " in row,row)
        require(float.fromhex(row.split(" margin=")[-1].split()[0])==1/256,row)
        nzone+=int(re.search(r'accepted=(\d+)',row).group(1))
        ratios.append(float(re.search(r'max ratio=(\S+)',row).group(1)))
    print(f"PASS finite m=7..199 ({len(ncases)}), {nodes} nodes, {splits} splits, {nonsplit} leaves, "
          f"{reached} local inclusions, {local} Hessian boxes, {retries} retries")
    print(f"PASS m>=200, {nzone} accepted endpoint boxes, printed maximum ratio {max(ratios)}")
    print("Source checksum",digest())

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jobs",type=int,default=3)
    ap.add_argument("--audit",action="store_true",help="read logs only, no mathematical replay")
    ap.add_argument("--reuse",action="store_true",help="use existing executables")
    ap.add_argument("--section",choices=["scalar","finite","zone","all"],default="all")
    args=ap.parse_args()
    if args.audit:
        audit()
        return
    stamp=digest()
    tic=time.monotonic()
    OUT.mkdir(exist_ok=True)
    if not args.reuse:
        subprocess.run(["./compile.sh"],check=True)
    if args.section in ("scalar","all"):
        for x in SCALAR:
            run(x)
    jobs=[]
    if args.section in ("finite","all"):
        jobs.extend(("finite",st,199,3) for st in range(7,10))
    if args.section in ("zone","all"):
        jobs.extend(("zone",p,3) for p in range(3))
    if jobs:
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for x in as_completed(pool.submit(run,*j) for j in jobs):
                x.result()
    if args.section=="all":
        require(stamp==digest(),"sources changed during replay")
        (OUT/"source.sha256").write_text(stamp+"\n")
        audit()
    print(f"Elapsed {time.monotonic()-tic:.2f} s", flush=True)
if __name__=="__main__":
    main()
