"""Replay the density regression with the stronger local coefficient."""
from pathlib import Path
from local_density import sharpen

src = Path(__file__).with_name('verify_density_price.py').read_text()
for old,new in [
    ('4064','4065'),
    ('result=upgrade(src)','result=sharpen(upgrade(src))'),
    ('K=du(g,p)','K=du(g,p)\n            k=dd(g,p)'),
    ('PASS density','PASS local density')
]:
    assert old in src
    src=src.replace(old,new)
exec(src)
