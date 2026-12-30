"""Rational derivative tests of global/ESCAPE.md, using a full-prefix oracle."""
from fractions import Fraction as F
from identity import rows,J
from descend import objective
import random

def total(r,a):
    K=rows(r,a,1,0)[3]
    H=rows(r,a,0,-1)[3]
    return K(len(a),1)[0],H(len(a),1)[0]-1

def paths(q,a,rd,d):
    m=len(a);z=[rd]
    for v in d:z.append(z[-1]+v)
    cur=[(F(1),F(1),F(0),F(0))]
    layers=[cur];count=0
    for i in reversed(range(m)):
        next=[]
        for t,w,dt,dw in cur:
            s=1-t;v=a[i];e=d[i]
            y=v*s;dy=e*s-v*dt;den=q[i]+y
            c=v*t/den
            dc=(e*t+v*dt-c*(z[i]+dy))/den
            u=v/q[i]
            du=(e-u*z[i])/q[i]
            assert dc==(du*t+u*(1+u)*dt)/(1+u*s)**2
            xi=dt+s*z[i+1]
            assert dt+dy+(1-t-y)*z[i]==(1-v)*xi+v*s*e
            assert dy+(1-y)*z[i]==-v*xi+z[i]+(1+v)*s*e
            assert q[i]+t+y+c*den==q[i+1]+t
            next.extend([(t+y,w,dt+dy,dw),(y,w*c,dy,w*dc+dw*c)])
            count+=1
        layers.append(next);cur=next
        assert sum((q[i]+t)*dw+(z[i]+dt)*w for t,w,dt,dw in cur)==z[-1]
    return layers[::-1],count

def test(r,a):
    m=len(a)
    q,C,_,h,_=rows(r,a,0,-1)
    b=C-1-q[-1]
    f,g=objective([r]+a)
    G,H=total(r,a)
    assert h(m,1)[0]==1+H and f*G==C+b*H
    # Relative-width deformations and simultaneous dilation.
    count=0
    for beta,alpha in [(1,[0]*m),(0,[1]*m),(0,[int(i==m//2) for i in range(m)]),
                       (0,[int(i<=m//2) for i in range(m)])]:
        D=[beta+sum((alpha[j]*a[j]/q[j+1] for j in range(i,m)),F(0)) for i in range(m)]
        rd=r*D[0];d=[a[i]*(D[i]-alpha[i]) for i in range(m)]
        layer,n=paths(q,a,rd,d);count+=n
        G1,H1=total(J(r,rd),[J(v,e) for v,e in zip(a,d)])
        direct=err=gdot=0
        for i,v in enumerate(a):
            u=v/q[i]
            for t,w,dt,dw in layer[i+1]:
                den=1+u*(1-t)
                direct-=alpha[i]*w*u*t/den**2
                err+=dw*u*t/den+w*u*(1+u)*dt/den**2
                gdot+=d[i]*w*t+v*(dw*t+w*dt)
        assert G1.x==G and H1.x==H and G1.y==gdot
        assert H1.y==sum(dw for _,_,_,dw in layer[0])==direct+err
        assert -direct>=sum(c*v/z for c,v,z in zip(alpha,a,q))
    layers,_=paths(q,a,0,[0]*m)
    # Full-prefix h and its t-derivative (E4), then each column of (E5),(E6).
    tail=0
    for i in reversed(range(m)):
        v=a[i]
        hv=shift=0
        for t,w,_,_ in layers[i+1]:
            s=1-t;y=v*s;z=q[i]+y
            h0,hp,_=h(i,y)
            hv+=w*(s*h(i,t+y)[1]+t*q[i]*h0/z**2+v*t*s*hp/z)
            shift+=w*v*t*h0/z**2
            df=0;P=1
            for j in reversed(range(i)):
                yj=s*a[j]*P;gj=a[j]-yj;zj=q[j]+yj
                hj,dhj,_=h(j,yj)
                df+=(yj+gj*yj/zj)*hj/zj-gj*yj*dhj/zj
                P*=1-a[j]
            assert df==s*h(i,t)[1]
        da=[J(x,int(i==j)) for j,x in enumerate(a)]
        g1,h1=total(r,da)
        assert h1.y==hv-tail
        assert (1-v)*g[i+1]==1+(q[-1]+v)*H/(f*G)+(1-v)*(b*h1.y/f-g1.y)/G
        tail+=shift
    return count

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    gen=random.Random(375921);tests=paths_checked=columns=0
    for m in range(1,8):
        for j in range(5):
            r=F(gen.randrange(1,7),[19,10**5,10**7,5,79][j])
            a=[F(gen.randrange(1,9),13) for i in range(m)]
            if j==1:a[m//2]=F(999,1000)
            if j==2:a=[F(3**i,10**5) for i in range(m)]
            if j==3 and m>1:a[0]=0*a[0]
            columns+=m
            paths_checked+=test(r,a);tests+=1
    print('PASS transport identities, rational cases',tests,'derivative columns',columns,
          'branch updates',paths_checked)
