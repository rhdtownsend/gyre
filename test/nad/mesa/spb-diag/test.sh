#!/bin/bash
#
# File     : test.sh
# Purpose  : gyre diagnostics testing script

. test_support

# Settings

EXEC=./gyre

IN_FILE=gyre.in

LABEL="MESA model for slowly pulsating B-type star (non-adiabatic diagnostics)"

if [[ "$DEBUG" == "yes" ]]; then
    REF_DIR=ref-debug
else
    REF_DIR=ref
fi

# Do the tests

run_gyre $EXEC $IN_FILE "$LABEL"
if [ $? -ne 0 ]; then
    exit 1;
fi

for REF_FILE in $REF_DIR/*.h5; do
    check_output `basename $REF_FILE`
    if [ $? -ne 0 ]; then
        exit 1;
    fi
done

# Clean up output files

rm -f summary.h5 detail.*.h5

# Finish

echo " ...succeeded"
