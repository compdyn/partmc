#!/bin/bash

# exit on error
set -e
# turn on command echoing
set -v
# make sure that the current directory is the one where this script is
cd ${0%/*}
# make the output directory if it doesn't exist
mkdir -p out

../../partmc run_act.spec
../../partmc run_none.spec
../../partmc run_off.spec
../../partmc run_aq.spec
../../partmc run_gas.spec
../../test_scavenge_process
