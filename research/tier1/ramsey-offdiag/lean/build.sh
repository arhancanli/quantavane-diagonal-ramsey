#!/bin/zsh
# Build in the order of our recorded run (RESULTS.txt). Needs elan; the first run fetches Mathlib v4.35.0 and its cache.
# OffdiagM_C1 and OffdiagM_Cm use about 5 GB of memory each. OffdiagM_red is the planted red control and must FAIL.
cd ${0:A:h}
lake exe cache get > /dev/null
mkdir -p .build
LP=$PWD/.build:$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean)
b() { # $1 module, $2 o (write .olean) or -
  local OUT=(); [[ $2 == o ]] && OUT=(-o .build/$1.olean)
  LEAN_PATH=$LP $LEAN -D maxHeartbeats=4000000 $OUT $1.lean > $1.out 2>&1; local rc=$?
  echo "RESULT $1 rc=$rc errors=$(grep -c ': error' $1.out) sorry=$(grep -c sorryAx $1.out) native=$(grep -c native_decide $1.lean) mathlib=$(grep -c '^import Mathlib' $1.lean) axioms=$(grep -o 'depends on axioms: .*' $1.out | head -1)"
  return $rc
}
for m in OffdiagDefs OffdiagSound OffdiagM_Data OffdiagM_C0 OffdiagM_C1 OffdiagM_C2 OffdiagM_Cm; do b $m o || exit 1; done
b OffdiagM -
b OffdiagM_red - && echo "RED CONTROL BUILT: something is wrong" || echo "RED OffdiagM_red failed, as it must"
