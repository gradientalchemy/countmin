#!/bin/bash
# Check directed rounding, input preconditions and equivalent compiler builds.
set -u
cd "$(dirname "$0")"
T=$(mktemp -d)
fail=0
B="$CERT_CC $CERT_CFLAGS ${INC:-}"
L="${LIB:-} -lmpfr -lgmp -lm"
$B -o $T/cert cert_brackets.c $L || exit 1
if command -v objdump >/dev/null 2>&1 && objdump -d $T/cert >/dev/null 2>&1; then DIS="objdump -d"; else DIS="otool -tv"; fi
n=$($DIS $T/cert 2>/dev/null | grep -Eci '\bv?f(n)?m(add|sub)[0-9a-z]*\b' || true)
echo "1. fused multiply-add instructions: $n"
[ "$n" = 0 ] || fail=1
chk() {
  out=$($T/cert "$@" 2>&1)
  rc=$?
  if [ $rc = 3 ] && ! echo "$out" | grep -q '^L_N'; then echo "   abort OK ($*): $(echo "$out" | tail -1)"; else
    echo "   abort FAILED rc=$rc ($*)"
    fail=1
  fi
}
echo "2. precondition aborts"
chk 3 0.3 0.16 200 0.0025 200 10080 956 # c_h not an integer
chk 3 0.1 0.16 200 0.0026 200 10080 956 # K = lambda/dt not an integer
chk 3 0.1 0.16 200 0.0025 200 10081 956 # KE does not divide K
chk 3 0.1 0.16 200 0.0025 200 10080 300 # c_h > N
chk 3 0.1 0.16 200 2.52 2 10 956        # huge step: h*c_hi > 1
chk 3 0.1 0.16 200 1e-3 200 10080 956   # exponent notation rejected (exact decimal parser)
chk 3 0.1 0.002 100 0.0025 20 9980 956  # N > Kbig
P5="2 0.1 0.25 200.0 0.0025 200 12000 800"
a=$($T/cert $P5 | grep -E '^(L_N|U_SK|U_CMS|hex)')
if "$CERT_CC" --version 2>/dev/null | grep -qi clang; then
  F0=$(echo "$CERT_CFLAGS" | sed 's/-O[0-3s]/-O0/')
  $CERT_CC $F0 ${INC:-} -o $T/cert0 cert_brackets.c $L
  b=$($T/cert0 $P5 | grep -E '^(L_N|U_SK|U_CMS|hex)')
  [ "$a" = "$b" ] && echo "3. -O0 == $CERT_CFLAGS: identical" || {
    echo "3. -O0 != $CERT_CFLAGS"
    fail=1
  }
else echo "3. GCC build is already -O0 (higher GCC levels are refused)"; fi
sed 's/fesetround(FE_DOWNWARD) == 0 \&\& fegetround() == FE_DOWNWARD/fesetround(FE_TONEAREST) == 0/; s/fesetround(FE_UPWARD) == 0 \&\& fegetround() == FE_UPWARD/fesetround(FE_TONEAREST) == 0/' cert_brackets.c >$T/flip.c
[ "$(grep -c 'FE_TONEAREST) == 0' $T/flip.c)" -ge 3 ] || fail=1
$B -o $T/flip $T/flip.c $L
c=$($T/flip $P5 | grep '^hex')
python3 -I - "$a" "$c" <<'PY' || fail=1
import sys, re
g = lambda s, k: float.fromhex(re.search(k + r'=(\S+)', s).group(1))
a, c = sys.argv[1], sys.argv[2]
ok = g(c, 'L_N') > g(a, 'L_N') and g(c, 'U_SK') < g(a, 'U_SK') and g(c, 'U_CMS') < g(a, 'U_CMS')
print('4. round-to-nearest mutant strictly inside the certified endpoints:', ok)
sys.exit(0 if ok else 1)
PY
rm -rf $T
[ $fail = 0 ] && echo "ALL ADVERSARIAL CERTIFICATE CHECKS PASSED" || {
  echo "ADVERSARIAL CHECKS FAILED"; exit 1
}
