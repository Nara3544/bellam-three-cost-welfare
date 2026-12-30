"""Exact rational checks on the exported 48-place CSV files only."""
from fractions import Fraction as F
from pathlib import Path
from small.compare import I
import csv,sys

def run(where):
    def table(name):
        with (where/(name+'.csv')).open() as fp:
            return list(csv.DictReader(fp))
    def col(row,label=''):
        x=I(row[label+'lower'],row[label+'upper'])
        assert x.l>=0 and x.h-x.l<=F(2,10**48)
        return x
    def match(a,b):
        d=a-b
        assert d.l<=0<=d.h
    t={p['coordinate']:col(p) for p in table('coordinates')}
    assert len(t)==15
    seller=table('seller');buyer=table('buyer')
    assert len(seller)==13 and len(buyer)==2049
    v0=[col(r,'cost_') for r in seller]
    s0=[col(r,'probability_') for r in seller]
    P=I(1);x=1/(1+t['r'])
    assert v0[0].l==v0[0].h==0 and s0[0].l>0
    F0=[s0[0]]
    for j in range(1,13):
        P*=1-t['a'+str(j)]
        F0.append(F0[-1]+s0[j])
        assert int(seller[j]['rank'])==j and v0[j-1].h<v0[j].l and s0[j].l>0
        match(s0[j]/F0[j],t['a'+str(j)])
        match(v0[j],1-x*P)
        match(F0[j]*(1-v0[j]),s0[0]*x)
    match(P,s0[0]);match(F0[-1],1)
    price={v['id']:col(v,'value_') for v in buyer}
    prob={v['id']:col(v,'probability_') for v in buyer}
    assert len(price)==2049 and price['root'].l==price['root'].h==1
    match(sum(prob.values(),I(0)),1)
    prev=None
    for row in buyer:
        label=row['id'];value=price[label]
        assert prob[label].l>F(6,10**24)
        if prev:assert value.l-prev.h>F(7,10**16)
        prev=value
        assert int(row['depth'])==label.count('.')
        if label=='root':assert row['parent']=='' and row['rank']=='0'
        else:assert label==row['parent']+'.'+row['rank']
    def gain(v):
        vals=[]
        for c,w in zip(v0,s0):
            diff=v-c
            vals.append(w*I(max(0,diff.l),max(0,diff.h)))
        return sum(vals,I(0))
    gains={k:gain(v) for k,v in price.items()}
    M=sum((v*w for v,w in zip(v0,s0)),I(0))
    D=M;loss=I(0);checked=set()
    for key,t0 in price.items():
        D+=prob[key]*gains[key]
        # Each child is a tie between its own reserve and the cost at j.
        for j in range(1,13):
            lbl=key+'.'+str(j)
            if lbl not in price:
                if t0.h>v0[j].l:
                    assert key=='root.'+str(j+1)
                    match(t0,v0[j])
                continue
            assert t0.l>v0[j].h
            u=price[lbl]
            match((t0-u)*F0[j-1],(t0-v0[j])*F0[j])
            lost=prob[key]*s0[j]*(t0-v0[j])
            match(lost,prob[lbl]*gains[lbl])
            checked.add(lbl);loss+=lost
    assert checked==set(price)-{'root'}
    zero_loss=sum((prob[k]*(gains[k]-v*s0[0]) for k,v in price.items()),I(0))
    match(zero_loss,loss)
    gamma=1-zero_loss/D
    match(gamma,t['gamma']);match(t['K']/(1+t['K']),t['gamma'])
    assert gamma.h-gamma.l<F(1,10**42)
    print('PASS CSV mass, profit, separation, reserve ties and balance on',len(checked),'edges')
    print('PASS welfare ratio from finite marginals, width below 1e-42')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'pair13')
