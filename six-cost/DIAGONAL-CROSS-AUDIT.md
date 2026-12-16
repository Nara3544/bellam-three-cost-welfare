# Independent audit of the six-parameter minimum

**Scope.** The check below concerns only the corrected six-parameter family, not unrestricted equality cases. The separately audited global reduction identifies its infimum with the unrestricted six-cost guarantee. The global localization, the exact small-box checker, and this auxiliary cross-check involve no fitted numerical constants used as proofs. All runs require assertions enabled.

## Localization and coordinates

The ordinary forced polynomial at K=4.73906 bounds the location of every point beating that odds level. The smaller odds reference 47390534928966/10¹³ used for the correction check is strictly below 4.73906 and strictly above the rational witness odds. Thus the two strict-sublevel inclusions compose without equality ambiguities. The correction check gives radii 750/10⁸ about the integer centers in its note. Reversing the final coordinate s into x=1−s places that box strictly inside the advertised dyadic Hessian box. Since a point strictly below the reference exists, the infimum is attained on that compact box and no point outside it attains the same minimum. Every denominator in the rational objective on the box and the one-tick enlargement is positive.

For the main checker's recurrence, a row j, state z has buyer value v=1−P_j x(1−z), with its positive costs indexed starting at zero and P_j the product of the first j remaining-mass factors. For i<j one has (v−c_i)/P_{i+1}=x(1−r), r=(1−z)∏_{i<l<j}(1−a_l). Its actual lost gain is q a_i x(1−r). The child value is 1−P_i x(1−a_i r); its gains divided by q are 1+x(∑_{l<i}a_l−1+a_i r), exactly the code's denominator. Structural zero-gain edges have zero weight identically, including in all derivatives. Separately, the auxiliary code below builds the actual seller costs and accepted masses, dropping structural zero edges and using the actual gain and child bids. The two rational objectives coincide by the identities just given, with seven exact rational sample comparisons as additional regression checks.

## Curvature and the 50-decimal range

The main checker replayed with minimum congruence row-margin floor 508797761641 in millionths and squared Frobenius norm 5643093. Strict diagonal dominance applied to AᵀHA gives H>I/20: for t=A u, tᵀHt is at least the margin times ‖u‖², while ‖t‖²≤‖A‖²_F ‖u‖². The elementary interval arithmetic and gradient/Hessian product and inverse rules were checked. As a separate matrix-positivity test, the auxiliary code directly eliminates the **unpreconditioned** interval Hessian minus I/20 returned by the main evaluator. At each step every exact trailing Schur complement remains enclosed, and the lower bounds for all diagonal pivots multiplied by 1000 and rounded down are

    2104, 1391, 956, 680, 447, 1376.

Thus both tests give the required strict curvature. At the fixed rational probe c, the separate positive-edge evaluator verifies 20‖∇F(c)‖<10⁻⁵³ and strict inequalities

    0.82575523973809726388086715745001257022322175013792
       < F(c)−10‖∇F(c)‖² ≤ min F ≤ F(c)
       < 0.82575523973809726388086715745001257022322175013793.

Indeed Taylor's integral lower bound on the whole dyadic box is F(c)+∇F(c)·(z−c)+‖z−c‖²/40. Minimizing this quadratic proves the lower inequality; at the boundary the distance exceeds 10⁻⁶, so the minimum is interior. Strict convexity gives a unique stationary minimum there. The stationary equations are rational with nonvanishing denominators, so clearing denominators isolates that solution in a rational box.

## Auxiliary cross-check

Append the following Python block to the small-box v2 Python verifier, or run the two sources concatenated in that order under Python 3.10+ without optimization. The block deliberately reuses the verifier's dyadic interval and AD arithmetic, probe and box, but independently builds the positive-edge objective for the value and gradient and uses a different matrix test for the Hessian. This is a cross-check, not a claim of an independently formalized theorem.

```python
# Cross-check with unnormalized high and seller values; traverse only actual positive edges,
# by their known ranks throughout the parameter cube. Last coordinate is x.
def direct(z):
    Y=1-z[5]
    C=[0]; F=[prod(1-r for r in z[:5])]
    W=[F[0]]
    for i in range(5):
        C.append(C[-1]+(z[5]*z[i] if i==0 else (1-C[-1])*z[i])+(Y if i==0 else 0))
        F.append(prod(1-r for r in z[i+1:5]))
        W.append(F[-1]*z[i])
    m=sum(c*w for c,w in zip(C,W));B=L=0
    B=1
    def descend(value,max_i,w,root):
        nonlocal L,B
        for i in range(1,max_i+1):
            f=W[i]*(value-C[i])
            cut=C[i]-f/F[i-1]
            E=sum(W[j]*(cut-C[j]) for j in range(i))
            weight=w*f/E
            B=B+m*weight
            L=L+w*f
            descend(cut,max(0,i-2 if root else i-1),weight,False)
    descend(1,5,1,True)
    return B/(B+L)
def chk_local():
    FF=direct([AD.var(i,I.bounds(x,x)) for i,x in enumerate(CENTER)])
    g2=sum(max(-z.lo,z.hi)**2 for z in FF.g)
    alo=82575523973809726388086715745001257022322175013792
    assert alo*SCALE**2<(FF.v.lo*SCALE-10*g2)*10**50
    assert FF.v.hi*10**50 < (alo+1)*SCALE
    assert 400*10**106*g2<SCALE**2
    H=ratio([AD.var(i,I.bounds(Q(l-1,2**h),Q(r+1,2**h))) for i,(l,r,h) in enumerate(bounds(17)[:5])],AD.var(5,I.bounds(Q(119103,131072),Q(119108,131072)))).H
    # Interval LDL^t in raw coordinates, using PSD(H−I/20) residual.
    diagonal=[]
    for i in range(6):
        H[i][i]-=I.bounds(Q(1,20),Q(1,20))
    for i in range(6):
        if H[i][i].lo <= 0:break
        diagonal.append(H[i][i].lo*1000//SCALE)
        for j in range(i+1,6):
            for k in range(i+1,6):
                H[j][k]=H[j][k]-H[j][i]*H[i][k]/H[i][i]
    assert diagonal==[2104,1391,956,680,447,1376]
    print('strict test passes; direct interval LDL pivots × 1000:',diagonal)
    for i in range(1,8):
        v=[Q(i+j+1,12+i+2*j) for j in range(6)]
        assert direct(v)==ratio(v[:5],v[5])
    print('seven exact rational direct tree samples pass')
chk_local()
```
