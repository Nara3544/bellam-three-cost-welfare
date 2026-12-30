set -eu
sed 's/I(4.0378)/I(up(4.0378))/' src/prelude.cpp > prelude_extra.cpp
c++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -I src prelude_extra.cpp -o .build/prelude_extra
.build/prelude_extra > decimal.log
