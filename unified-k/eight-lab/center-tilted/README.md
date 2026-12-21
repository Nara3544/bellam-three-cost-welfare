# Wider CENTER exclusion at the eight-cost milestone

At the same CENTER anchor as the three-inner projection, this package widens the excluded outer prefix radius from \(1/20000\) to \(1/1250\), using a new affine-reference lower bound and an exterior screen with 32 closed prefix cells. It does not enlarge the MIXED prefix or establish a global, pointwise welfare floor.

1. Replay the original THREE_INNER_PROJECTION Hessian certificate, which covers the \(1/1250\) prefix width and the \(\pm3/100\) inner cube.
2. [Tilted local proof](CENTER_TILTED_LOCAL.md) certifies a normalized residual above \(2/10^6\) on that cube and widened prefix, independently of any exact inner minimizer location.
3. [Widened exterior proof](CENTER_WIDE_EXTERIOR.md) excludes every remaining inner candidate for that prefix range, using signs of the actual odds or their gradient.

Compile each C++ source with GCC C++17 (`-std=c++17 -O3`) and run in the listed order. The exact count guards are included in the two new standalone binaries.
