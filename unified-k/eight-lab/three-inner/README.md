# Three-inner local and exterior certificates

This directory takes a fixed small box for the first five hazards and investigates the remaining two hazards plus scale in the eight-cost equal-profit diagonal threshold-tree family. The two selected prefix boxes are rational anchors, not claimed minimizers.

1. [Local projection](THREE_INNER_PROJECTION.md): on two explicit inner cubes the fixed-odds residual has inner Hessian larger than \(4I\), a unique interior conditional minimum, and a positive residual at every inner point when the prefix is in the specified small concentric boxes.
2. [Exterior screening](THREE_INNER_EXTERIOR.md): throughout the rest of the necessary **inner** range for those same small outer prefix boxes, each leaf is infeasible, already covered by (1), value-safe, or nonstationary for the actual odds. Therefore no hypothetical below-milestone global minimizing diagonal can have its first five hazards in either specified small box.

Replay in that order:

    g++ -std=c++17 -O3 verify_three_inner_convexity.cpp -o verify_three_inner_convexity
    ./verify_three_inner_convexity
    g++ -std=c++17 -O3 verify_three_inner_exterior.cpp -o verify_three_inner_exterior
    ./verify_three_inner_exterior

These results cover only the stated local prefix sets and do not establish the eight-cost global diagonal lower bound or the unrestricted sharp guarantee. The exterior screens stationary candidates; they do not certify a pointwise welfare inequality on every exterior point.
