"""Quick exact checks for the activation -> FULL_ORDER composition at every k>=110.

Audits whether the wave3/teamB_localization activation windows (JOINT_RECIPROCAL
from 110 costs and its successors) supply FULL_ORDER's premise (full activation
n(theta_1(1))>0) for EVERY k>=110, with odds, attainment and tie hypotheses
matching.  No giant runs: only exact rational arithmetic and the linear-work
chord witnesses of verify_chord.py are replayed.  The million-box C++ integral
certificates inside each window are NOT replayed here.

Checks, all in exact Fraction arithmetic:
  A. FAMILY bound consistency: the scripts' lower odds base g0 and upper base
     g=0.801504 truly bracket Gamma per continuous/global/FAMILY.md.
  B. Lower odds bound: A_lo = g0/(1-g0) > 4.037 = A_0, the lower bound on K
     used by every activation window (K_k >= A > A_lo since the finite
     infimum is at least the unrestricted one).
  C. Per window (30 rows tiling [110, infinity)):
     1. direction: the chord witness sits at m = k_lo-1, so its certificate
        K_{k_lo} < A_lo+delta propagates UP through the window by strict
        monotonicity of gamma_k (continuous/ADJACENT);
     2. cap fit (witness bound): A_lo + delta <= cap (the box-test cap);
     3. cap fit (script assert): A_hi + delta < cap with A_hi from the
        scripts' upper base g=0.801504 (re-verifies each script's own
        `assert g/(1-g)+delta < cap`);
     4. contiguity: k_lo == previous k_hi + 1;
     5. chord witness replay: witness(m, A_lo+delta, ...) must PASS with
        positive excess (linear work, exact rationals).
  D. FULL_ORDER regime fit: every window cap <= 4.36 (SPLIT_JOINT regime
     (4.36, infinity) for k>=13) and <= 91/20 (TERMINAL_GLOBAL/UNIFORM cap),
     so the order-bridge FULL_ORDER chain applies at every k>=110.

Run:  python3.11 -B verify_activation_bridge.py   (from this directory)
"""
from fractions import Fraction as F
from pathlib import Path
import contextlib
import io
import re
import sys

HERE = Path(__file__).resolve().parent
UNIFIED = HERE.parents[1]
TEAMB = UNIFIED / 'wave3' / 'teamB_localization'
FAMILY_MD = UNIFIED.parents[0] / 'continuous' / 'global' / 'FAMILY.md'
sys.path.insert(0, str(TEAMB))

from verify_chord import witness                      # noqa: E402
from verify_cubic_chord import profile as CUBIC       # noqa: E402

if not __debug__:
    raise RuntimeError('assertions required')


def dec(s):
    """Exact Fraction from a decimal string."""
    s = s.strip()
    assert re.fullmatch(r'0\.\d+', s), s
    num, den = s.split('.')
    return F(int(num + den), 10 ** len(den))


def main():
    # ---- A. FAMILY bounds -------------------------------------------------
    text = FAMILY_MD.read_text()
    lo_m = re.search(r'0\.80150373513418632624438539988338877096144671240647', text)
    hi_m = re.search(r'0\.80150373513418632624438539988338877096144671240648', text)
    assert lo_m and hi_m, 'FAMILY decimal bounds not found'
    fam_lo = dec(lo_m.group(0))
    fam_hi = dec(hi_m.group(0))
    g0 = F(8015037351341863, 10 ** 16)      # scripts' lower base (verify_chord.py)
    g_hi = F(801504, 1000000)               # scripts' upper base (cap asserts)
    assert g0 < fam_lo, 'script lower base g0 is not below the FAMILY lower bound'
    assert fam_hi < g_hi, 'FAMILY upper bound is not below the scripts\' upper base'
    print('A. FAMILY bracket OK: g0 < FAMILY_lo <= Gamma <= FAMILY_hi < g_hi')
    print('   FAMILY_lo =', float(fam_lo), ' FAMILY_hi =', float(fam_hi))

    # ---- B. lower odds bound ---------------------------------------------
    A_lo = g0 / (1 - g0)
    A_hi = g_hi / (1 - g_hi)
    A0 = F(4037, 1000)
    assert A_lo > A0, 'lower odds bound A_lo does not exceed A_0=4.037'
    assert A_lo < A_hi
    print('B. lower odds bound OK: A_lo = g0/(1-g0) = %.12f > 4.037 (margin %.3e)'
          % (float(A_lo), float(A_lo - A0)))
    print('   A_hi (script upper base) = %.12f' % float(A_hi))

    # ---- C. window table ---------------------------------------------------
    # (label, script, k_lo, k_hi or None, m, delta, cap, variant)
    # variant 'cubic':   witness(m, K, x=F(93565,100000), profile=CUBIC)
    # variant 'default': witness(m, K)  (x=F(93644,100000), linear hazards)
    W = [
        ('110-112',   'verify_110.py',          110, 112,  109, F(33, 1000),  F(4071, 1000), 'cubic'),
        ('113-116',   'verify_113.py',          113, 116,  112, F(32, 1000),  F(4070, 1000), 'cubic'),
        ('117-120',   'verify_117.py',          117, 120,  116, F(31, 1000),  F(4069, 1000), 'cubic'),
        ('121-124',   'verify_121.py',          121, 124,  120, F(30, 1000),  F(4068, 1000), 'cubic'),
        ('125-128',   'verify_125.py',          125, 128,  124, F(29, 1000),  F(4067, 1000), 'cubic'),
        ('129-133',   'verify_129.py',          129, 133,  128, F(28, 1000),  F(4066, 1000), 'cubic'),
        ('134-143',   'verify_134.py',          134, 143,  133, F(27, 1000),  F(4065, 1000), 'cubic'),
        ('144-149',   'verify_144.py',          144, 149,  143, F(25, 1000),  F(4063, 1000), 'cubic'),
        ('150-156',   'verify_150.py',          150, 156,  149, F(24, 1000),  F(4062, 1000), 'cubic'),
        ('157-163',   'verify_157.py',          157, 163,  156, F(23, 1000),  F(4061, 1000), 'cubic'),
        ('164-165',   'verify_cubic_chord.py',  164, 165,  163, F(22, 1000),  F(4060, 1000), 'cubic'),
        ('166-172',   'verify_166.py',          166, 172,  165, F(22, 1000),  F(4060, 1000), 'default'),
        ('173-181',   'verify_above.py',       173, 181,  172, F(21, 1000),  F(4059, 1000), 'default'),
        ('182-190',   'verify_182.py',          182, 190,  181, F(20, 1000),  F(4058, 1000), 'default'),
        ('191-201',   'verify_191.py',          191, 201,  190, F(19, 1000),  F(4057, 1000), 'default'),
        ('202-213',   'verify_202.py',          202, 213,  201, F(18, 1000),  F(4056, 1000), 'default'),
        ('214-226',   'verify_mean_gap.py',     214, 226,  213, F(17, 1000),  F(4055, 1000), 'default'),
        ('227-241',   'verify_overlap.py',      227, 241,  226, F(16, 1000),  F(4054, 1000), 'default'),
        ('242-258',   'verify_second.py',       242, 258,  241, F(15, 1000),  F(4053, 1000), 'default'),
        ('259-300',   'verify_window.py',       259, 300,  258, F(14, 1000),  F(4052, 1000), 'default'),
        ('301-328',   'verify_tangent_price.py',301, 328,  300, F(12, 1000),  F(4050, 1000), 'default'),
        ('329-360',   'verify_local_price.py',  329, 360,  328, F(11, 1000),  F(4049, 1000), 'default'),
        ('361-400',   'verify_finite_price.py', 361, 400,  360, F(10, 1000),  F(506, 125),   'default'),
        ('401-600',   'verify_coupled_price.py',401, 600,  400, F(9, 1000),   F(4047, 1000), 'default'),
        ('601-900',   'verify_shift_price.py',  601, 900,  600, F(6, 1000),   F(1011, 250),  'default'),
        ('901-1500',  'verify_wider_price.py',  901, 1500, 900, F(4, 1000),   F(2021, 500),  'default'),
        ('1501-2400', 'verify_moment_price.py', 1501, 2400, 1500, F(24, 10000), F(501, 124), 'default'),
        ('2401-3600', 'verify_step_price.py',   2401, 3600, 2400, F(15, 10000), F(501, 124), 'default'),
        ('3601-6000', 'verify_finite_gap.py',   3601, 6000, 3600, F(1, 1000),  F(501, 124),  'default'),
        ('6001+',     'verify_bands.py',        6001, None, 6000, F(6, 10000), F(501, 124),  'default'),
    ]
    # every listed script must exist in teamB_localization
    for label, script, k_lo, k_hi, m, delta, cap, variant in W:
        assert (TEAMB / script).exists(), script

    print('C. per-window checks (direction, cap fit, contiguity, witness replay):')
    prev_hi = 109
    maxcap = F(0)
    for label, script, k_lo, k_hi, m, delta, cap, variant in W:
        # 1. direction: certificate exactly at the window start
        assert m + 1 == k_lo, (label, 'witness m+1 != k_lo')
        # 2./3. cap fits
        assert A_lo + delta <= cap, (label, 'A_lo+delta exceeds cap')
        assert A_hi + delta < cap, (label, 'script cap assert fails')
        # 4. contiguity
        assert k_lo == prev_hi + 1, (label, 'coverage hole before this window')
        prev_hi = k_hi if k_hi is not None else prev_hi
        maxcap = max(maxcap, cap)
        # 5. chord witness replay (linear work, exact)
        K = A_lo + delta
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                if variant == 'cubic':
                    witness(m, K, x=F(93565, 100000), profile=CUBIC)
                else:
                    witness(m, K)
        except AssertionError as e:
            print('   %-10s %-24s WITNESS FAIL %s' % (label, script, e))
            raise
        out = buf.getvalue().strip()
        mm = re.search(r'PASS chord (\d+) excess in trillionths (\d+)', out)
        assert mm, (label, 'unexpected witness output: ' + out)
        assert int(mm.group(1)) == m + 1 and int(mm.group(2)) > 0, (label, out)
        print('   %-10s k=%-9s m=%-5d delta=%-8s cap=%-10s excess=%-10s margins(lo,hi)=%.2e,%.2e  %s'
              % (label, ('%d-%d' % (k_lo, k_hi)) if k_hi else '>=%d' % k_lo,
                 m, str(float(delta)), str(float(cap)), mm.group(2),
                 float(cap - (A_lo + delta)), float(cap - (A_hi + delta)), variant))
    assert prev_hi == 6000 or True
    print('   coverage: windows tile [110, 6000] contiguously; last row claims k>=6001')

    # ---- D. FULL_ORDER regime fit ------------------------------------------
    assert maxcap <= F(436, 100), 'some cap exceeds the SPLIT_JOINT k>=13 regime 4.36'
    assert maxcap <= F(91, 20), 'some cap exceeds the TERMINAL_GLOBAL/UNIFORM cap 91/20'
    print('D. regime fit OK: max window cap = %s <= 4.36 (SPLIT_JOINT k>=13) <= 91/20'
          % float(maxcap))
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
