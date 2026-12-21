#!/usr/bin/env python3
"""Direct exact monetary-coordinate audit on the two published example sellers."""
from verify_reserve_coupled import seller, theta, geometry, signed_cut
from fractions import Fraction as F

def exact_best_partition(o,t,x):
    # Get the actual feasible positive bid pieces including tie boundaries by
    # slicing R-v jointly at all line intersections; check projection samples.
    c,Fj,_=o
    n=len(c)
    lines={(F(0),q) for q in [F(0),*c,x]}
    # Positive-unconstrained p_j vs all higher p_l transitions v=tie.
    for i in range(t+1,n):
       for j in range(i+1,n):
          lines.add((F(0),(Fj[j]*c[j]-Fj[i]*c[i])/(Fj[j]-Fj[i])))
    # Along reserve-bid indifference and opt-out, v is affine in R.
    lines |= {(F(1),F(0))}
    lines |= {(Fj[t]/(Fj[t]-Fj[j]),-Fj[j]*c[j]/(Fj[t]-Fj[j])) for j in range(t+1,n)}
    return lines

def ind_coverage_examples():
    cases=[
     ((328,156),(713,718),F(113,20),F(67,77)),
     ((65,76,32,103,51,98,21),(937,927,939,944,950,949,933),F(204903,45097),F(231,281)),
    ]
    nroot=nlow=0
    for aa,yy,K,g in cases:
     o=seller([F(j,1000) for j in aa],[F(j,1000) for j in yy]); c,Fj,fs=o; m=len(aa)
     # Direct money-unit best profit enumerator and all point/interval
     # representative reserves for a given fixed buyer value.
     def cut(v,R):
       if v<=R:return -1
       ans=min({R,*[cj for cj in c if cj>=R]},key=lambda p:(-(v-p)*sum(f for f,cj in zip(fs,c) if cj<=p),p))
       return len([ci for ci in c if ci<=ans])-1
     def probes(cuts):
       cuts=sorted(cuts)
       return sorted(set(cuts)|{(a+b)/2 for a,b in zip(cuts,cuts[1:])})
     def exact_root_cutoffs():
       ans=[]
       for i in range(1,m+1):
        spans=set(CUTS)
        miss=[r for r in probes(spans) if r<1 and cut(F(1),r)<i]
        if not miss:ans.append(F(0));continue
        # Every interval adjacent to a cut has a constant accepted rank.
        ans.append(max([r for r in spans if r<1 and cut(F(1),r)<i]+
                       [y for x,y in zip(sorted(spans),sorted(spans)[1:]) if cut(F(1),(x+y)/2)<i]))
       return ans
     CUTS={F(0),*c,F(1)}
     for t in range(m+1):
       L=c[t];U=c[t+1] if t<m else F(1)
       for j in range(t+1,m+1):
          r=1-Fj[j]*(1-c[j])/Fj[t]
          if L<r<U:CUTS.add(r)
     assert exact_root_cutoffs()==theta(o,F(1))
     for k in range(1,m+1):
      _,_,_,score,root_cells,low_cells,capscore=signed_cut(o,K,{k},g,True)
      roots=list(root_cells())
      for R in probes(CUTS):
       if R==1:continue
       rank=cut(F(1),R)
       assert any(L<=R<=U and j==rank and c[t]<=R< (c[t+1] if t<m else 1) for t,j,L,U in roots)
       nroot+=1
      M,E,weights,h,w=geometry(o,K)
      for t,j,L,U in roots:
       for cap in {h,*[z for z,_ in weights]}:
        lines=exact_best_partition(o,t,cap)
        bounds={L,U}
        for a0,a1 in lines:
          for b0,b1 in lines:
           if a0==b0:continue
           r=(b1-a1)/(a0-b0)
           if L<r<U:bounds.add(r)
        B=capscore(t,L,U,cap)
        for R in probes(bounds):
          if R==1 or cut(F(1),R)!=j or not c[t]<=R<(c[t+1] if t<m else 1):continue
          vals={a0*R+a1 for a0,a1 in lines if 0<=a0*R+a1<=cap}
          # Test breakpoints and representatives of their open intervals.
          for v in probes(vals):
           z=cut(v,R)
           assert any(i==z and a<=v<=b for i,a,b in low_cells(t,L,U,cap))
           assert score(v,z)<=B
           nlow+=1
    assert (nroot,nlow)==(328,103410), (nroot,nlow)
    print("PASS direct monetary root cutoffs and arrangement checks", nroot,nlow)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    ind_coverage_examples()
