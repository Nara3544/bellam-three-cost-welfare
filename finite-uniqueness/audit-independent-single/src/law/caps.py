"""Certified buyer compression for the k=13 data. All comparisons are integers.
The guarantee holds with the *true* enclosed seller, for every tie rule.
The output shows achievable upper bounds, not an optimization over all buyers."""
import csv,argparse
from collections import deque
from pathlib import Path
from array import array
base=Path(__file__).resolve().parent.parent/'pair13'
digits=48;B=10**digits;SHIFT=10000
def num(s):
    a,b=s.split('.')
    assert len(b)==digits and a in ('0','1')
    return int(a+b)
def fmt(x):
    assert 0<=x<=B
    return str(x//B)+'.'+str(x%B).zfill(digits)
def ceil(x,y):
    assert y>0
    return (x+y-1)//y
def data(name):
    with (base/name).open() as f:return list(csv.DictReader(f))
def proof():
    c=data('seller.csv');v=data('buyer.csv');N=len(v)
    assert len(c)==13 and N==2049
    gamma=data('coordinates.csv')[-1]
    assert gamma['coordinate']=='gamma'
    g=num(gamma['upper']);gl=num(gamma['lower'])
    def gain(x,d):
        other='lower' if d=='upper' else 'upper'
        return sum(num(y['probability_'+d])*max(0,x-num(y['cost_'+other])) for y in c)
    u=[num(y['value_lower'])-SHIFT for y in v]
    p=[num(y['probability_lower']) for y in v]
    left=B-sum(p)
    assert min(u)>0 and 0<=left<=2*N and min(p)>0
    E=[gain(x,'lower') for x in u]
    assert all(x<y for x,y in zip(E,E[1:]))
    W=[0];S=[0]
    D=sum(num(y['cost_lower'])*num(y['probability_lower']) for y in c)*B
    for row,m in zip(v,p):
        w=num(row['probability_upper'])
        W.append(W[-1]+w)
        S.append(S[-1]+w*gain(num(row['value_upper']),'upper'))
        D+=m*gain(num(row['value_lower']),'lower')
    # W is in 10^-48, E in 10^-96, all loss sums in 10^-144.
    extra=left*B**2
    def group(i,j):
        return S[j]-S[i]-E[i]*(W[j]-W[i])
    old=[0]+[None]*N
    result=[];paths=[];checks=0
    for n in range(1,N+1):
        queue=deque();new=[None]*(N+1);row=array('H',[0])*(N+1)
        for i in range(n-1,N):
            if old[i] is not None:
                # Line b-a x. Slopes -a strictly decrease.
                a=E[i];b=old[i]-S[i]+a*W[i]
                while len(queue)>1:
                    a1,b1,j1=queue[-2];a2,b2,j2=queue[-1]
                    if (b2-b1)*(a-a2)<(b-b2)*(a2-a1):break
                    queue.pop()
                queue.append((a,b,i))
            x=W[i+1]
            while len(queue)>1:
                a1,b1,j1=queue[0];a2,b2,j2=queue[1]
                if b2-b1>(a2-a1)*x:break
                queue.popleft()
            a,b,k=queue[0]
            new[i+1]=b-a*x+S[i+1]
            row[i+1]=k
            if i<60 or ((i==N-1 or i==n+374) and (n<16 or n%64==0)):
                assert new[i+1]==min(old[j]+group(j,i+1) for j in range(n-1,i+1) if old[j] is not None)
                checks+=1
        assert 0<=new[N] and (n==1 or new[N]<=old[N])
        old=new;paths.append(row)
        L=old[N]+extra
        assert L<D
        shift=min(B-gl,ceil(g*L,D-L));ratio=min(B,ceil(g*D,D-L))
        result.append([n,fmt(ceil(L,B**2)),fmt(shift),fmt(ratio)])
    def reconstruct(n):
        j=N;out=[];loss=0;total=0
        assert 1<=n<=N
        for t in range(n-1,-1,-1):
            i=paths[t][j]
            assert 0<=i<j
            m=sum(p[i:j])+(left if i==0 else 0)
            total+=m
            out.append([i+1,j,fmt(u[i]),fmt(m)])
            loss+=group(i,j);j=i
        assert not j and total==B and fmt(ceil(loss+extra,B**2))==result[n-1][1]
        return out[::-1]
    print('PASS exact one-sided certificate for',N,'caps,',checks,'DP minima checked by enumeration')
    def starts(n):
        j=N;v=[]
        for t in range(n-1,-1,-1):
            j=paths[t][j];v.append(j)
        assert j==0
        return v[::-1]
    return result,reconstruct,starts
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    parser=argparse.ArgumentParser()
    parser.add_argument('out',type=Path)
    parser.add_argument('--n',type=int,nargs='+',default=[13,64,256])
    x=parser.parse_args()
    x.out.mkdir(parents=True,exist_ok=True)
    res,concrete,_=proof()
    def save(name,header,rows):
        with (x.out/name).open('w',newline='') as fp:
            w=csv.writer(fp,lineterminator='\n');w.writerow(header);w.writerows(rows)
    save('caps.csv',['n','benchmark_loss_upper','excess_ratio_upper','ratio_upper'],res)
    for n in x.n:
        rows=concrete(n)
        save('cap_'+str(n)+'.csv',['first_buyer_row','last_buyer_row','value','probability'],rows)
    for n in [1,2,8,13,32,64,128,256,512,1024,2048,2049]:
        print('PASS n',n,'excess <=',res[n-1][2])
