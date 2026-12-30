set -eu
sed '/I step2=/i\
         require(sq(s).l>=u.h,"monotonicity");' src/region.cpp > region_extra.cpp
c++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -I src region_extra.cpp -o .build/extra
.build/extra >extra.log
