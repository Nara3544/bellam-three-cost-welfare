"""Run the four missing closed slices in exact dyadic pieces without a time limit."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib, subprocess, tempfile
base = Path(__file__).resolve().parent
src = (base/'verify_order_split_drop_uniform.cpp').read_text()
anchor = ' rec(x);printf("PASS'
if src.count(anchor)!=1: raise ValueError('unexpected source')
src = src.replace(anchor,''' int part;
 if(scanf("%d",&part)!=1 || part<0 || part>=64)return 2;
 x[0]={.125+(64*j+part)/1024.,.125+(64*j+part+1)/1024.};
 rec(x);printf("PASS''')
out = base/'checkpoints'/hashlib.sha256(src.encode()).hexdigest()
out.mkdir(parents=True,exist_ok=True)
def run(j):
    total=0
    for part in range(64):
        file=out/f'{j}-{part}.txt'
        if not file.exists():
            result=subprocess.run([exe,str(j)],input=str(part)+'\n',text=True,stdout=subprocess.PIPE)
            if result.returncode:
                print('UNRESOLVED',j,part,result.stdout,flush=True)
                return False
            line=result.stdout.strip()
            if not line.startswith(f'PASS {j} '): raise ValueError(line)
            tmp=file.with_suffix('.tmp')
            tmp.write_text(line+'\n')
            tmp.replace(file)
        label,slice_id,count=file.read_text().split()
        if label!='PASS' or int(slice_id)!=j or int(count)<=0: raise ValueError(file)
        total+=int(count)
        print('piece',j,part,total,flush=True)
    print('PASS slice',j,total,flush=True)
    return True
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'verify'
    subprocess.run(['clang++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off','-x','c++','-','-o',exe],input=src,text=True,check=True)
    with ThreadPoolExecutor(4) as pool:
        if not all(list(pool.map(run, [7,8,9,10]))): raise SystemExit(1)
