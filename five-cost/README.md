# Five costs: certified lower and upper bounds

A seller on five costs and a buyer on nine values certify that the five-cost sharp guarantee is **strictly below 0.83065234636779748596** (approximately 83.0652%). The matching unrestricted lower theorem currently proved is $24/29\approx0.82758620689655$. The exact guarantee remains open.

- [Lower-bound proof](LOWER.md), [independent audit](LOWER-AUDIT.md), and [standalone certificate checker](verify_24_29.py)
- [Construction and exact witness](WITNESS.md)
- [Independent audit of the upper bound](AUDIT.md)

Run `python3 -B verify.py` and `python3 -B verify_independent.py` without disabling assertions. Both use standard-library rational arithmetic. The two scripts cover every designer reserve, including all 11 breakpoints, all intervening cells, and the tail.

For the lower bound run `python3 -B verify_24_29.py` with NumPy installed. It checks four polynomials with integer arithmetic and outward rounding.
