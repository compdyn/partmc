#!/bin/bash

# exit on error
set -e
# turn on command echoing
set -v
# make sure that the current directory is the one where this script is
cd ${0%/*}

# The optical properties written by test_mosaic_1.sh (do_optical yes) must be
# finite, the scattering cross sections positive, and the asymmetry
# parameters within [-1, 1]. The absorption cross section is extinction less
# scattering, which for non-absorbing particles is rounding error of either
# sign (about 1e-21 m^2, against scattering of 1e-15 m^2 or more), so it only
# has to be above -1e-18 m^2.
check() {
    # check FILE VARIABLE MIN MAX: all values in [MIN, MAX], none NaN
    ncdump -v $2 $1 | awk -v var=$2 -v lo=$3 -v hi=$4 '
        /^data:/ { d = 1; next }
        d && $1 == var { v = 1; sub(/^[^=]*=/, "") }
        v { last = ($0 ~ /;/); gsub(/[;,]/, " ")
            for (i = 1; i <= NF; i++) {
                n++
                if ($i ~ /[nN][aA][nN]/ || $i + 0 < lo || $i + 0 > hi) bad++
            }
            if (last) v = 0 }
        END { printf "%s: %d values, %d out of range\n", var, n, bad
              exit (n == 0 || bad > 0) }'
}
for f in out/mosaic_0001_000000*.nc ; do
    echo $f
    check $f aero_scatter_cross_sect 1e-40 1
    check $f aero_absorb_cross_sect -1e-18 1
    check $f aero_asymmetry -1 1
done
