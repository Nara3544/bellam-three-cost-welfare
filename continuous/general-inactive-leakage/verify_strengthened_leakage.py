#!/usr/bin/env python3
"""Independent exact synthetic transition-tree checks, not a range exclusion."""
from fractions import Fraction as Fr
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled (not -O)")
F = Fr
rng = Random(831770)
records = gates = strong_count = 0

for support in range(4, 10):
    for case in range(32):
        ell = rng.randrange(1, support - 1)
        c = [F()] + sorted(F(j, 10**3) for j in rng.sample(range(30, 970), support - 1))
        original = [rng.randrange(2, 32) for j in c]
        f = [F(j, sum(original[:ell+1])) for j in original]
        Q = f[0]
        p = [sum(f[:i+1]) for i in range(ell+1)]
        K = F(21, 5)
        h = c[1] / 9
        d = K * Q * h
        def L(v):
            return sum(fi * max(0, v-ci) for fi,ci in zip(f,c))
        B = [L(ci) for ci in c[:ell+1]]
        assert L(h) == d/K
        sig = [F()] + [(B[i]-L(h))/(p[i-1]*(c[i]-h)) for i in range(1,ell+1)]
        bare = [F()] + [Q/p[i-1] for i in range(1,ell+1)]
        for i in range(1,ell+1):
            assert sig[i] >= bare[i] > 0
        Gamma = sum(B[i]/sig[i] for i in range(1,ell+1))
        Gamma0 = sum(B[i]/bare[i] for i in range(1,ell+1))
        assert 0 < Gamma <= Gamma0
        A = K * B[ell] - d
        U_rank = [F()] * (ell+1)
        Z_rank = [F()] * (ell+1)
        H_rank = [F()] * (ell+1)
        N_rank = [F()] * (ell+1)
        b = c[ell]
        mu = sum(fi*ci for fi,ci in zip(f[:ell+1],c[:ell+1]))
        mu1 = (1-Q)*b-mu
        full_chord = (B[ell]-L(h))/(b-h)
        dispersion = retained_moment = concentration = 0
        maxv = 0
        parent_total = []
        trans = []
        W = F()
        def prefix_subtree(v, weight, rank):
            """Return total weight and telescoped score for descending retained nodes."""
            assert h < v < c[rank]
            mass = weight
            score = weight * (K*L(v)-d)
            for j in range(1, rank):
                if v <= c[j] or rng.randrange(3)==0:
                    continue
                g = f[j]*(v-c[j])
                u = c[j]-g/p[j-1]
                if u <= h:
                    continue
                m, s = prefix_subtree(u, weight*g/L(u), j)
                mass += m
                score += s
            return mass, score
        for j in range(ell+1, len(c)):
            v = c[ell] + (1-c[ell]) * F(rng.randrange(1, 100), 100)
            we = F(rng.randrange(1,20), rng.randrange(8,30))
            W += we
            maxv = max(maxv, v)
            leaf_g = 0
            for i in range(1,ell+1):
                if v <= c[i] or rng.randrange(4)==0:
                    continue
                g = f[i]*(v-c[i])
                t = c[i]-g/p[i-1]
                u = h+(t-h)*F(rng.randrange(1,11),10)
                if u <= h:
                    continue
                assert L(u) <= B[i]-sig[i]*g <= B[i]-bare[i]*g
                top_t = b - (1-p[i-1])*(v-b)/p[i-1]
                u = min(u, top_t)
                if u <= h:
                    continue
                top_delta = full_chord*(1-p[i-1])*(v-b)
                debit_delta = B[ell]-L(u)
                assert debit_delta >= top_delta >= 0
                assert L(c[i]) <= B[ell]*c[i]/b
                leaf_g += g
                H, J = prefix_subtree(u,we*g/L(u),i)
                assert A > 0 and J > 0 and H >= we*g/(B[i]-sig[i]*g)
                assert J <= (K*B[i]-d)*H-K*we*sig[i]*g*g/(B[i]-sig[i]*g)
                Z_rank[i] += we*g
                U_rank[i] += J
                H_rank[i] += H
                N_rank[i] = max(N_rank[i], J/(we*g))
                trans.append((we,g,i))
                concentration += we*g*top_delta
                retained_moment += we*g*c[i]
                dispersion += we*g*(b/c[i]-1)
                records += 1
            assert leaf_g <= mu1+(1-Q)*(v-b)
            parent_total.append((we,leaf_g,v))
        if not trans:
            continue
        J, Z, Hp = sum(U_rank), sum(Z_rank), sum(H_rank)
        N = max(N_rank)
        H = W+Hp
        U = F(19,20)*J
        z = U/N
        debit = sum(we*g*g/(B[i]/sig[i]-g) for we,g,i in trans)
        assert W*Gamma > Z > z > 0
        assert Z == sum(we*g for we,g,v in parent_total)
        assert debit >= Z*Z/(W*Gamma-Z)
        assert U + K*z*z/(W*Gamma-z) <= A*Hp
        assert K*z*z/(W*Gamma-z) > K*z*z/(W*Gamma0)
        width = A*H-U-A*z/Gamma
        assert width > 0 and width*width >= 4*A*K*z*z/Gamma
        low = Z/Gamma
        high = H-J/A
        assert low < W < high
        for i in range(1,ell+1):
            if not U_rank[i]:
                continue
            z_i = U_rank[i]/N_rank[i]
            Gi = B[i]/sig[i]
            assert W*Gi > Z_rank[i] >= z_i > 0
            assert U_rank[i]+K*z_i*z_i/(W*Gi-z_i) <= (K*B[i]-d)*H_rank[i]
        # Heterogeneous rank caps preserve the same one-dimensional convex debit.
        den = sum(B[i]/sig[i]*N_rank[i]**2 for i in range(1,ell+1))
        debit2 = sum(Z_rank[i]**2/(W*B[i]/sig[i]-Z_rank[i])
                     for i in range(1,ell+1) if Z_rank[i])
        
        # Use the *smallest positive* cap for the cross-rank subtraction.
        Nmin = min(x for x in N_rank if x)
        assert W*den-Nmin*U > 0
        assert debit2 >= U*U/(W*den-Nmin*U)
        # Count-free tagged-top parent coefficient and global Jensen.
        coef = full_chord/(2*(1-c[1])*(1-Q))
        l0 = Z/W
        delta = coef*l0*max(0,l0-mu1)
        if delta > 0: strong_count += 1
        assert 0<=delta < B[ell]
        assert concentration >= coef*W*l0*l0*max(0,l0-mu1)
        debit3 = z * (coef*(z/W)*max(0,z/W-mu1)) / (B[ell]-coef*(z/W)*max(0,z/W-mu1))
        assert U + K*debit3 <= A*Hp
        assert dispersion >= b*Z*Z/retained_moment-Z
        m1 = sum(we*v for we,g,v in parent_total)*(mu-mu**2/((1-Q)*maxv))
        assert m1 >= retained_moment >0
        rdisp = max(0, b*z*z/m1-z)
        assert U + K*(rdisp + z*z/(W*Gamma-z)) <= A*Hp
        gates += 1
print(f"PASS exact strengthened leakage: {records} transitions, {gates} scalar gates, {strong_count} positive count-free debits")
