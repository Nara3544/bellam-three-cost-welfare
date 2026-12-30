"""Check individual shape and endpoint certificates and spline witness logs."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import sys,re
base=Path(__file__).resolve().parent.parent

def constants():
    assert F('3.01')/33**2/(1-F('3.01')/34)<F('.009')
    assert sum(F(5)**j/factorial(j) for j in range(9))>1+F('1.11')/F('.017')
    assert F(25,2)*F('1.11')**21/factorial(21)<F('9e-17')
    assert F(1,2)/13/14/(1-F(1,2)/15/16)<F('.09')

def check(d):
    constants()
    def data(name):return iter((d/('fine_'+name+'.txt')).read_text().splitlines())
    x,y=data('front'),data('interior')
    good=0
    for k in ('4.030000','4.360000'):
        for mode in (1,0):
            b='0.00000000' if mode else '0.91226000'
            line=next(x)
            assert line.startswith('PASS endpoints K '+k+' beta '+b+' major '+str(mode)+' ')
            info=line.split()[8:]
            val=dict(zip(info[::2],map(F,info[1::2])))
            assert val['nodes']+1==2*(val['discarded']+val['kept'])
            assert 0<val['depth']<45 and min(val['lower'],val['diagonal'])>0
            b='0.00000000' if mode else '0.91200000'
            a=c=t=0
            for j in range(1,17):
                line=next(y).split()
                assert line[::2]==['band','covered','tested','peak'] and int(line[1])==j
                u,v,w=map(int,line[3::2])
                assert u>=a and v>=c and w>=t
                a,c,t=u,v,w
            line=next(y)
            assert line.startswith('PASS shape K '+k+' beta '+b+' major '+str(mode)+' ')
            info=line.split()[8:]
            val=dict(zip(info[::2],map(F,info[1::2])))
            assert val['nodes']+16==2*(val['discarded']+val['kept'])
            assert 0<val['depth']<46 and min(val['gap'],val['h'])>0
            assert val['kept']==a and val['tested']==c and val['peak']==t
            assert 60*a<=val['cells']<=c and val['cells'].denominator==1
            good+=int(val['cells'])
    assert next(x,None)==next(y,None)==None
    print('PASS four endpoint and four shape certificates, 64 bands,',good,'accepted time cells')
    z=data('witness')
    r0=('0.193318','0.173187')
    L0=('0.90056604','0.86888228')
    for n in (1,8,32,128,512,2048):
        for j in range(2):
            line=next(z)
            assert line.startswith('n='+str(n)+' ')
            v=re.findall(r'(\w+)\[([^,]+),([^\]]+)\]',line)
            assert [t[0] for t in v]==['r','L','K','T','That','ratio']
            u={a:(F(b),F(c)) for a,b,c in v}
            assert all(0<l<=h for l,h in u.values())
            for a,q in [('r',r0[j]),('L',L0[j]),('K',('4.03','4.36')[j])]:
                assert u[a][0]<=F(q)<=u[a][1]
            i,s=u['ratio']
            assert i>F('.079') and s<F('.088')
            assert i<=1-u['T'][0]/u['That'][1]+F('1e-13')
            assert s>=1-u['T'][1]/u['That'][0]-F('1e-13')
            if n==2048:assert i>F(('.08774244','.08154520')[j])
    assert next(z)=='PASS limiting relative Hessian witnesses at both odds'
    assert next(z,None)==None
    print('PASS twelve trial splines and limiting supremum in (.08774244,.088)')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    check(Path(sys.argv[1]) if len(sys.argv)>1 else base/'logs')
