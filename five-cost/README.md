# Five costs: exact rational upper bound

A seller on five costs and a buyer on nine values certify that the five-cost sharp guarantee is **strictly below 0.83065234636779748596** (approximately 83.0652%). This is not an exact determination of the guarantee.

- [Construction and exact witness](WITNESS.md)
- [Independent audit](AUDIT.md)

Run `python3 -B verify.py` and `python3 -B verify_independent.py` without disabling assertions. Both use standard-library rational arithmetic. The two scripts cover every designer reserve, including all 11 breakpoints, all intervening cells, and the tail.
