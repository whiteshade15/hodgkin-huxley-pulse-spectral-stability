#!/bin/sh
# Complete proof. Debian/Ubuntu: gcc, libflint-dev (3.0.1), pip install python-flint numpy. About 25 minutes on 4 cores, 120 MB of disk.
set -e
cd "$(dirname "$0")"
mkdir -p build; for f in tube big; do gcc -O2 -o build/$f $f.c -lflint -lm; done; gcc -O2 -fopenmp -o build/evans evans.c -lflint -lm
cd build; K=$(cat ../K.txt)
./tube $K 6.4e-74 16 1000 dump.txt            # rigorous tube around the orbits, 4 min
python3 ../block.py end.txt tail.txt 0.0024 5.5   # existence, return to rest, essential spectrum
./big dump.txt tail.txt 70                    # no eigenvalue with |lambda| >= 70
if ./big dump.txt tail.txt 30; then echo "FAIL negative control"; exit 1; fi   # must fail: the line "FAIL" printed here is expected
./evans dump.txt tail.txt 77 5  70 0 70 29 29 24  70 29 29 70 58 24  29 70 -0.1 70 29 24  -0.1 70 -0.1 18 52 40  -0.1 18 -0.1 0 36 60
echo "ALL CHECKS PASSED"   # every program returns a nonzero status otherwise
