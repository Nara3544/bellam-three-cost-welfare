"""Exact signs of the Bernstein lower polynomials at dyadic probes."""
from math import comb
from outer_poly import build_diagonal,exact_tensor
from outer_check import rescale_to_int32
import numpy as np

def sign(B,d):
    for size in B.shape:
        n=size-1
        weights=np.array([comb(n,i)*(d-1)**(n-i) for i in range(size)],dtype=object)
        B=np.tensordot(weights,B,axes=(0,0))
    return int(B>0)-int(B<0)

if __name__=='__main__':
    B=exact_tensor(build_diagonal(7,454,100))
    C=rescale_to_int32(B)
    for d in (16,32,64,128,256,512):
        print(d, sign(B,d),sign(C,d),flush=True)
