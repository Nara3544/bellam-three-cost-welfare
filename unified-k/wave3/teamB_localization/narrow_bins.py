"""Use a second harmonic parameter when the unused fraction is small."""
import re


def extend(code, py):
    first='        if lam>=' if py else '        if(lam>='
    last='        j+=md(dd(lam,U-lam)'
    assert code.count(first)==code.count(last)==1
    start=code.index(first)
    stop=code.index(last,start)
    basic=code[start:stop]
    narrow=basic.replace('160000000','80000000')
    narrow=re.sub(r'\b580000000\b','640000000',narrow)
    narrow=narrow.replace('dd(640000000,420000000)','dd(640000000,360000000)')
    narrow=narrow.replace('1550000000),420000000)','1550000000),360000000)')
    if py:
        narrow=narrow.replace('(560000000,640000000)', '(560000000,580000000),(580000000,600000000),(600000000,620000000),(620000000,640000000)')
        basic=basic.replace('if lam>=','if lam!=640000000 and lam>=')
    else:
        narrow=narrow.replace('560000000,640000000}', '560000000,580000000,600000000,620000000,640000000}')
        basic=basic.replace('if(lam>=','if(lam!=640000000 && lam>=')
    assert narrow.count('360000000')>=3 and '620000000' in narrow
    tail=code[stop:]
    assert tail.count('lam==580000000')==1
    return code[:start]+narrow+basic+tail.replace('lam==580000000','lam>=580000000')
