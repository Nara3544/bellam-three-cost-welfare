"""Supplement TANGENT_PRICE with a tangent at floor(4D/5)."""
def strengthen(cut):
    a='        if(saving>0)'
    b='        if saving>0:'
    assert cut.cpp.count(a)==cut.py.count(b)==1
    cut.cpp=cut.cpp.replace(a,'''        if(saving>0){
            I pivot=4*L/5;
            I intercept=2*mu(pivot,pivot)+mu(L,U-pivot);
            I rate=min(intercept/24,dd(md(L,U-pivot),P));
            I upper=mu(intercept,E)-md(rate,saving);
            if(md(lhs,md(md(U+pivot,U+pivot),U+pivot))>mu(B-U,upper))return true;
        }
'''+a)
    cut.py=cut.py.replace(b,'''        if saving>0:
            pivot=4*L//5
            intercept=2*mu(pivot,pivot)+mu(L,U-pivot)
            rate=min(intercept//24,dd(md(L,U-pivot),P))
            upper=mu(intercept,E)-md(rate,saving)
            if md(lhs,md(md(U+pivot,U+pivot),U+pivot))>mu(B-U,upper):return
'''+b)
