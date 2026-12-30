"""Rule out a second stationary value of the continuous family in (9).

Uses the dyadic operations and already proved root enclosure from limit.py.
See CONTINUUM.md. No data files or external libraries are required.
"""
from limit import I, ONE, req, rng, data, exp, display, endpoints


def map_box(r,Q,K):
    g=K/(1+K)
    a=r/(1+r)
    p=exp(r-Q)
    T=1-p/(1+r)
    M=T-p*a-(1-T)*(Q-r)
    ell=M/(K*p)
    b=Q-r
    for key,x in [('g',g),('a',a),('T',T),('p',p),('M',M),
                  ('ell',ell),('log-ratio',b)]:
        print(key,display(x,25))
    req(g.lo>rng('.801','.801').hi and g.hi<rng('.802','.802').lo,'g')
    req(a.lo>rng('.063','.063').hi and a.hi<rng('.064','.064').lo,'a')
    req(T.lo>rng('.471','.471').hi and T.hi<rng('.473','.473').lo,'T')
    req(0<ell.lo<ell.hi<a.lo,'ell')
    req(p.lo>ONE//2,'p')
    req(((1-p)*(g-M/((K+1)*p*a))-(1-g)).hi<0,'strict high slack')
    req(((1-a)*b).hi<rng('.65','.65').lo,'low moment')
    print('PASS equal-revenue parameters and J2')


def check():
    r0,Q0,K=endpoints()
    map_box(r0,Q0,K)
    # Enlarge (9). The extra slack covers binary64 as well as decimal boxes.
    todo=[(rng('.00999','.38001'),rng('.32999','1.35001'),0)]
    core=(rng('.067430','.068360'),rng('.638710','.641440'))
    excluded=inside=depth=0
    while todo:
        r,Q,n=todo.pop()
        depth=max(n,depth)
        req(n<80,'unresolved box')
        A=Q-r
        if A.hi<rng('.24999','.24999').lo or A.lo>rng('1.00001','1.00001').hi:
            excluded+=1
            continue
        if all(a.lo>=b.lo and a.hi<=b.hi for a,b in zip((r,Q),core)):
            inside+=1
            continue
        vec,_=data(r,Q,K)
        if any(x.lo>0 or x.hi<0 for x in vec):
            excluded+=1
            continue
        if (r.hi-r.lo)*2>Q.hi-Q.lo:
            mid=(r.lo+r.hi)//2
            todo.extend([(I(r.lo,mid),Q,n+1),(I(mid,r.hi),Q,n+1)])
        else:
            mid=(Q.lo+Q.hi)//2
            todo.extend([(r,I(Q.lo,mid),n+1),(r,I(mid,Q.hi),n+1)])
    req(inside>0,'root missing')
    print('PASS stationary coordinates in (9), excluded',excluded,'inside',inside,'depth',depth)


if __name__=='__main__':
    check()
