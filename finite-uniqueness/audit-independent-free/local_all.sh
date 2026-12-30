set -eu
sed '/if(!c.run/d' src/finite.cpp > local_all.cpp
c++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -I src local_all.cpp -o .build/local_all
.build/local_all > local_all.log
