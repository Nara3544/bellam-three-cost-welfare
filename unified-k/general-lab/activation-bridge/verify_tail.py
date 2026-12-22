"""Replay the band certificate without any buyer-grid construction."""
from pathlib import Path
from fractions import Fraction as F
if not __debug__: raise RuntimeError('assertions required')
p=Path(__file__).resolve().parents[2]/'wave3/teamB_localization/verify_bands.py'
s=p.read_text()
i=s.index("exec(edit((here/'verify_buyer_grid.py')")
j=s.index('for end,num in floors.items():',i)
assert s[i:j].count('exec(')==1 and s[i:j].count('\n')==2
g=F(8015037351341863,10**16)
G=F(801504,10**6)
assert 4<g/(1-g)<G/(1-G)<F(501,124)-F(6,10000)
exec(compile(s[:i]+s[j:],str(p),'exec'),{'__file__':str(p),'__name__':'__main__'})
