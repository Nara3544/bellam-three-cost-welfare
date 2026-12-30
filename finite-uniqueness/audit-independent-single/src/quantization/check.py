"""Read both phase estimates and the finite samples as decimal rationals."""
from fractions import Fraction as F
from decimal import Decimal as D,getcontext
from pathlib import Path
import re,sys
getcontext().prec=60
logs=Path(__file__).resolve().parents[1]/'logs'
labels=['variance','slope','saving','root_ratio','width_r','width_Q','log_rate','rate','phase','factor_odd','factor_even']
def bounds(s):
    a,b=map(F,s.split(','))
    assert a<=b
    return a,b
def decimal(y):
    return D(y.numerator)/y.denominator
def overlap(u,v):
    assert max(u[0],v[0])<=min(u[1],v[1])
def phase(folder):
    rows=(folder/'quant_phase.txt').read_text().splitlines()
    assert rows[-1]=='PASS one fewer buyer, continuous ratio and two parities'
    ans={}
    for row,k in zip(rows[-len(labels)-1:-1],labels):
        assert row.startswith(k+' [')
        ans[k]=bounds(row.split('[')[1][:-1])
        assert ans[k][1]-ans[k][0]<F('1e-25')
    for k,s in [('saving','0.03252619174311096564'),('variance','0.01829881855278879917'),('root_ratio','0.90144165410129044337'),('rate','0.64486732567399491280'),
                 ('factor_odd','0.02564817149665044786'),('factor_even','0.01830166410116207829')]:
        a,b=ans[k]
        assert F(s)<=a<=b<F(s)+F('1e-20')
    for k,s,t in [('log_rate','-0.438710679974284','-0.438710679974282'),
                  ('factor_odd','0.025648171496649','0.025648171496652'),
                  ('factor_even','0.018301664101161','0.018301664101163')]:
        a,b=ans[k]
        assert F(s)<a<=b<F(t)
    overlap(ans['variance'],tuple(4*a*b for a,b in zip(ans['slope'],ans['saving'])))
    overlap(ans['factor_even'],tuple(a*b for a,b in zip(ans['width_Q'],ans['factor_odd'])))
    return ans
def finite(folder,ph):
    rows=(folder/'quant_finite.txt').read_text().splitlines()
    rows=[line for line in rows if line.startswith("PASS ")]
    assert len(rows)==19 and rows[-1]=='PASS 18 independent finite logarithm checks'
    out=[]
    for m,row in zip([2**j-i for j in range(3,12) for i in (1,0)],rows):
        assert row.startswith('PASS m=%d '%m)
        vals=list(map(bounds,re.findall(r'\[([^\]]+)\]',row)))
        assert len(vals)==4 and all(y<0 for x,y in vals[:3])
        l,u=vals[3]
        assert 0<l<=u and max(abs(1-l),abs(u-1))*m<10
        # Check the signs, exponent offsets and logarithm convention
        # independently at the midpoint, without relying on float conversion.
        h=int(m%2==0)
        pred=m*decimal(ph['log_rate'][0])-(3*m-5+h)*D(m).ln()
        pred+=decimal(ph['factor_even' if h else 'factor_odd'][0]).ln()
        ratio=(decimal(sum(vals[2])/2)-pred).exp()
        assert decimal(l)<ratio<decimal(u)
        out+=vals
    return out
def main(dual):
    ph=phase(logs);vals=finite(logs,ph)
    print('PASS 11 phase intervals; 18 sample ratios and logarithm convention')
    if dual:
        pp=phase(logs/'mp');vv=finite(logs/'mp',pp)
        for k in labels:overlap(ph[k],pp[k])
        for u,v in zip(vals,vv):overlap(u,v)
        print('PASS 256/384-bit constants and 72 independent finite interval overlaps')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main(sys.argv[1:]==['--mp'])
