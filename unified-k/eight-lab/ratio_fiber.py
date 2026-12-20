"""Exact four-ratio range test at the negative STREAM control's base."""
from fractions import Fraction as Q
from math import comb
from unittest.mock import patch
import json
import numpy as np
from c1_probe_build import vm, build_k8
from stream_witness import POINT, CONTROL, HERE

def controls():
    var=vm.P.var
    def specialize(i):
        if 6<=i<=9:
            return var(i)
        return vm.P({(0,)*11:POINT[i if i<6 else 6]})
    with patch.object(vm.P,'var',staticmethod(specialize)):
        p=build_k8(5)
    b=np.full((7,6,5,4),Q(0),dtype=object)
    for m,v in p.d.items():
        assert not any(m[:6]+m[10:])
        b[m[6:10]]=v
    for axis,size in enumerate(b.shape):
        C=np.array([[Q(comb(i,j),comb(size-1,j)) for j in range(size)]
                    for i in range(size)],dtype=object)
        b=np.moveaxis(np.tensordot(C,b,axes=(1,axis)),0,axis)
    return b

def split(b,axis):
    x=np.moveaxis(b,axis,0)
    L,R=x.copy(),x.copy()
    for i in range(1,len(x)):
        x=(x[1:]+x[:-1])/2
        L[i],R[-1-i]=x[0],x[-1]
    return np.moveaxis(L,0,axis),np.moveaxis(R,0,axis)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    b=controls()
    w=json.loads((HERE/'stream_witness.json').read_text())
    assert b[CONTROL]==Q(int(w['exact_value_numerator']),int(w['exact_value_denominator']))<0
    assert (b<0).sum()==1
    left,right=split(b,0)
    assert left.min()>4739235 and right.min()>5324
    for i in (1,2,3):
        assert split(b,i)[1][CONTROL]==b[CONTROL]
    print("PASS first ratio halves, lower floors",left.min()//1,right.min()//1)
