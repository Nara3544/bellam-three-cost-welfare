#!/usr/bin/env python3
"""Exact comparisons and link check for the nine-cost composition note."""
from fractions import Fraction as Q
from pathlib import Path
import re

here = Path(__file__).resolve().parent
T = Q(448146, 100000)
U9 = Q(817566823906909671, 10**18)
G8 = Q(204903, 250000)
LO8 = Q(8196122808638203740766950262248028729147701039549613172, 10**55)
LO9 = Q("0.8175668239069014854613409629559547932914478684938624341724290736013254")
HI9 = Q("0.8175668239069014854613409629559547932914478684938624341724290736013255")
KW = Q(44814591370690667, 10**16)          # odds constant of k9-middle

assert LO9 < HI9 < U9 < T / (1 + T) < G8 < LO8
assert HI9 / (1 - HI9) < U9 / (1 - U9) < T < Q(91, 20)
assert HI9 / (1 - HI9) < KW < T

cases = [{8}, {4, 5, 6, 7}, {3}, {2}, {1}, {0}]
assert sum(map(len, cases)) == 9 and set().union(*cases) == set(range(9))

links = re.findall(r"\]\((?!http)([^)#]+)", (here / "README.md").read_text())
for link in links:
    assert (here / link).exists(), link
print("PASS", len(links), "links")
