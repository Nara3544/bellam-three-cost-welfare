from decimal import Decimal as D, getcontext
import subprocess,random
getcontext().prec=108
rng=random.Random(39201)
h=D('1e-24')
def objective(x,k):
    r,*a=x
    c=1+r
    q=[r]
    for b in a:
        c/=1-b
        q.append(q[-1]+b)
    s=1+q[-1]
    def u(i,t):
        if i==0:return s-c
        b=a[i-1]
        v=b*(1-t)
        return u(i-1,t+v)+b*t*(k+u(i-1,v)/(q[i-1]+v))
    return s-u(len(a),D(1))
rows=[];values=[]
for m in (7,8,9,10,11,12):
    x=[D('.09375')]+[D(22+2*j)/D(64*m) for j in range(m)]
    x=list(map(lambda y:D(float(y)),x))
    k=D('4.375')
    for p in range(4):
        v=[D(rng.randrange(-8,9))/8 for i in x]
        w=[D(rng.randrange(-8,9))/8 for i in x]
        if p==0:v=[D(1)]+[D(0)]*m
        if p==1:w[-1]=-sum(w[:-1])
        if p==2:v=[D(0),D(1)]+[D(0)]*(m-1);w=[D(0)]*m+[D(1)]
        def f(i,j):return objective([a+h*(i*b+j*c) for a,b,c in zip(x,v,w)],k)
        values.append((f(1,1)-f(1,-1)-f(-1,1)+f(-1,-1))/(4*h*h))
        for sign in (1,-1):
            d=[a+sign*b for a,b in zip(v,w)]
            rows.append(' '.join(map(str,[m,x[0],k,d[0],0,*x[1:],*d[1:]])))
out=subprocess.check_output(['.build/test_enclosures'],input='\n'.join(rows)+'\n',text=True).splitlines()
assert len(out)==len(rows)
for i,y in enumerate(values):
    (a,b),(c,d)=[[D(float.fromhex(t)) for t in line.split()[2:4]] for line in out[2*i:2*i+2]]
    assert (a-d)/4<=y<=(b-c)/4,(i,y,a,b,c,d)
print(len(values),'mixed directional differences enclosed, m=7..12')
