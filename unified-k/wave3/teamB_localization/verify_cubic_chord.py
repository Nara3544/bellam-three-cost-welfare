"""Reuse the 166–172 activation parameters from 164 costs."""
from fractions import Fraction as F
from verify_chord import witness

if not __debug__:
    raise RuntimeError('assertions required')


def profile(t):
    return (5695 + 1894*t - 996*(t*t-F(1,3)) + 540*(t**3-F(3,5)*t))/10000


if __name__ == '__main__':
    g = F(8015037351341863,10**16)
    witness(163, g/(1-g)+F(22,1000), x=F(93565,100000), profile=profile)
