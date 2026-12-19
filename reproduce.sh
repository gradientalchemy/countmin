#!/bin/bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"
export JOBS=${JOBS:-4}
OUTROOT=$(mkdir -p "${OUT:-out}" && cd "${OUT:-out}" && pwd)
BIN="$OUTROOT/bin"
mkdir -p "$BIN"
CC=${CC:-cc}
if [ -z "${MPFR_PREFIX:-}" ]; then
  for d in /opt/homebrew /usr/local /opt/local; do
    if [ -f "$d/include/mpfr.h" ]; then
      MPFR_PREFIX=$d
      break
    fi
  done
fi
INC=""
LIB=""
if [ -n "${MPFR_PREFIX:-}" ]; then
  INC="-I$MPFR_PREFIX/include"
  LIB="-L$MPFR_PREFIX/lib"
fi
export MOVIELENS_TRACE=${MOVIELENS_TRACE:-$HERE/data/ml_trace_movieids_dense.txt}
log() { printf '\n== %s\n' "$*"; }

pick_cert_cc() {
  if [ -n "${CERT_CC:-}" ]; then
    :
  elif command -v clang >/dev/null 2>&1; then
    CERT_CC=clang
  else
    CERT_CC=gcc
  fi
  if [ -z "${CERT_CFLAGS:-}" ]; then
    if "$CERT_CC" --version 2>/dev/null | grep -qi clang; then
      CERT_CFLAGS="-O2 -ffp-model=strict"
    else
      CERT_CFLAGS="-O0 -std=gnu11 -frounding-math -ffp-contract=off -fno-fast-math"
    fi
  fi
  case " $CERT_CFLAGS " in
    *" -ffast-math "* | *" -Ofast "*)
      echo "REFUSED: fast-math flags break directed rounding" >&2
      exit 2
      ;;
  esac
  if ! "$CERT_CC" --version 2>/dev/null | grep -qi clang; then
    case " $CERT_CFLAGS " in
      *" -O0 "*) ;;
      *)
        echo "REFUSED: GCC builds of the certificate must use -O0 (GCC -O1/-O2 move arithmetic across fesetround; see ROUNDING.md)" >&2
        exit 2
        ;;
    esac
  fi
}
build_cert() {
  pick_cert_cc
  log "certificate toolchain: $($CERT_CC --version | head -1) ; flags: $CERT_CFLAGS"
  $CERT_CC $CERT_CFLAGS -o "$BIN/fenv_test" src/certificate/fenv_test.c -lm
  if ! "$BIN/fenv_test" | tee "$OUTROOT/fenv_test.txt" | grep -q 'ok=1 ok2=1'; then
    echo "ROUNDING SELF-TEST FAILED: this compiler/flag combination does not honour the rounding mode." >&2
    echo "The certificate cannot be built with it. See ROUNDING.md." >&2
    exit 3
  fi
  $CERT_CC $CERT_CFLAGS $INC -o "$BIN/cert_brackets" src/certificate/cert_brackets.c $LIB -lmpfr -lgmp -lm
  $CERT_CC $CERT_CFLAGS $INC -Isrc/certificate -o "$BIN/cert_unit_test" src/certificate/cert_unit_test.c $LIB -lmpfr -lgmp -lm
  $CC -O2 -o "$BIN/ode_check" src/certificate/ode_check.c -lm
  echo "$CERT_CC $CERT_CFLAGS" >"$OUTROOT/cert_toolchain.txt"
}
build_other() {
  $CC -O2 -o "$BIN/cavity_picard" src/percolation/cavity_picard.c -lm
  $CC -O2 -o "$BIN/cu_mixed" src/percolation/cu_mixed.c -lm
  $CC -O2 -o "$BIN/clean_ce" src/percolation/clean_ce.c -lm
  $CC -O2 -o "$BIN/profile" src/zipf/profile.c -lm
  $CC -O2 -o "$BIN/cavity_mt" src/zipf/cavity_mt.c -lm
  $CC -O2 -o "$BIN/zipf_cu" src/zipf/zipf_cu.c -lm
  $CC -O2 -std=gnu11 -o "$BIN/mm_sim" src/matched_memory/sim.c -lm
  $CC -O2 -std=gnu11 -o "$BIN/vw_sim" src/variable_width/sim.c -lm
  $CC -O2 -o "$BIN/cusim_oracle" src/matched_memory/cusim_oracle.c -lm
  $CC -O2 -o "$BIN/clean_ode" src/matched_memory/clean_ode.c -lm
  $CC -O2 -o "$BIN/invert_ode" src/matched_memory/invert_ode.c -lm
}
runjobs() { python3 -I scripts/runjobs.py; }
need_trace() {
  if [ ! -f "$MOVIELENS_TRACE" ]; then
    echo "MovieLens trace not found at $MOVIELENS_TRACE: run data/fetch_movielens.sh first (see DATA.md)" >&2
    exit 4
  fi
}

m_check() {
  build_cert
  log "certificate unit tests (interval primitives vs 256-bit MPFR)"
  "$BIN/cert_unit_test" | tee "$OUTROOT/cert_unit_test.txt"
}
m_certificate() {
  build_cert
  O="$OUTROOT/certificate"
  mkdir -p "$O"
  log "certified brackets at the 15 points (Table 1)"
  OUT_DIR="$O" BIN_DIR="$BIN" python3 -I src/certificate/run_certificate.py configs/bracket_points.json
  log "validity check against the high-accuracy ODE reference"
  OUT_DIR="$O" BIN_DIR="$BIN" python3 -I src/certificate/run_ode_check.py
  log "adversarial checks (aborts, -O0/-O2 identity, rounding mutation, FMA scan)"
  CERT_CC="$CERT_CC" CERT_CFLAGS="$CERT_CFLAGS" INC="$INC" LIB="$LIB" OUT_DIR="$O" bash src/certificate/adversarial.sh | tee "$O/adversarial.txt"
}
m_percolation() {
  build_other
  O="$OUTROOT/percolation"
  mkdir -p "$O/supercritical" "$O/clean_ce" "$O/p1_check"
  log "percolating loads (Table 2 / S2), clean present-key error (Table S5), P1 cross-check"
  OUT_DIR="$O" BIN_DIR="$BIN" bash src/percolation/jobs.sh | runjobs
  OUT_DIR="$O" python3 -I src/percolation/analyze_supercritical.py >"$O/supercritical_summary.txt"
}
m_zipf() {
  build_other
  O="$OUTROOT/zipf"
  mkdir -p "$O/solver" "$O/sim" "$O/profiles"
  log "Zipf s=0.8 limit (Tables S3-S4)"
  OUT_DIR="$O" BIN_DIR="$BIN" bash src/zipf/jobs.sh profiles | runjobs
  OUT_DIR="$O" BIN_DIR="$BIN" bash src/zipf/jobs.sh main | runjobs
  OUT_DIR="$O" python3 -I src/zipf/analyze_zipf.py >"$O/zipf_limit_summary.txt"
}
m_matched_memory() {
  need_trace
  build_other
  O="$OUTROOT/matched_memory"
  mkdir -p "$O"
  log "matched-memory study (Table 3 / S6, Table S7, kappa*, e*, online arms, clipping negatives)"
  OUT_DIR="$O" BIN_DIR="$BIN" python3 -I src/matched_memory/run_jobs.py
  OUT_DIR="$O" BIN_DIR="$BIN" python3 -I src/matched_memory/run_oracle.py
  OUT_DIR="$O" BIN_DIR="$BIN" BRACKET_POINTS="$HERE/configs/bracket_points.json" python3 -I src/matched_memory/theory_inversion.py >"$O/theory_inversion.txt"
  OUT_DIR="$O" BIN_DIR="$BIN" python3 -I src/matched_memory/analyze.py >"$O/analyze.txt"
}
m_variable_width() {
  need_trace
  build_other
  O="$OUTROOT/variable_width"
  mkdir -p "$O"
  log "variable-width CU arm (paper Section 5 remark and Section 7 negatives; Supplement S12)"
  OUT_DIR="$O" BIN_DIR="$BIN" python3 -I src/variable_width/run_jobs.py
  OUT_DIR="$O" BIN_DIR="$BIN" python3 -I src/variable_width/run_oracle.py
  OUT_DIR="$O" BIN_DIR="$BIN" python3 -I src/variable_width/analyze.py >"$O/analyze.txt"
}
m_timing() {
  O="$OUTROOT/timing"
  mkdir -p "$O"
  $CC -O3 -o "$BIN/hybrid" src/timing/hybrid.c -lm
  $CC -O3 -o "$BIN/direct" src/timing/direct.c -lm
  log "OPT-IN running-time study (hardware-dependent)"
  OUT_DIR="$O" BIN_DIR="$BIN" python3 -I src/timing/run_timing.py
  OUT_DIR="$O" python3 -I src/timing/analyze_timing.py | tee "$O/timing_summary.txt"
}
m_smoke() {
  build_cert
  build_other
  O="$OUTROOT/smoke"
  mkdir -p "$O"
  log "smoke: certificate unit tests"
  "$BIN/cert_unit_test" | tail -1
  log "smoke: certificate at point 5 (d=2, alpha=0.1, beta=0.25, Lambda=200)"
  OUT_DIR="$O" BIN_DIR="$BIN" python3 -I src/certificate/run_certificate.py configs/bracket_points.json 4
  log "smoke: percolation solver and simulator"
  OUT_DIR="$O" BIN_DIR="$BIN" bash src/percolation/jobs.sh smoke | runjobs
  log "smoke: Zipf profile, solver and simulator"
  OUT_DIR="$O" BIN_DIR="$BIN" bash src/zipf/jobs.sh smoke | runjobs
  log "smoke: matched-memory simulator, one P1 job"
  "$BIN/mm_sim" two P1 0 12021001 cu16 >"$O/smoke_mm.jsonl"
  python3 -I scripts/verify.py smoke "$OUTROOT"
}
case "${1:-}" in
  check) m_check ;;
  smoke) m_smoke ;;
  certificate) m_certificate ;; percolation) m_percolation ;; zipf) m_zipf ;;
  matched_memory) m_matched_memory ;; variable_width) m_variable_width ;; timing) m_timing ;;
  full)
    m_check
    m_certificate
    m_percolation
    m_zipf
    m_matched_memory
    m_variable_width
    log "full run finished; now run ./reproduce.sh verify"
    ;;
  verify) python3 -I scripts/verify.py full "$OUTROOT" ;;
  tables)
    python3 -I scripts/make_tables.py "$OUTROOT" "$OUTROOT/tables" >/dev/null
    if diff -r expected/tables "$OUTROOT/tables"; then
      echo "TABLES IDENTICAL TO expected/tables"
    else
      echo "Tables differ as shown above. Off the reference platform (macOS/arm64) the Monte Carlo tables are expected to differ at"
      echo "the level of their standard errors; ./reproduce.sh verify decides (STATISTICAL policy, see RESULTS_MAP.md)."
    fi
    ;;
  *)
    printf '%s\n' \
      'Usage: ./reproduce.sh COMMAND' \
      'Checks: check, smoke, verify, tables' \
      'Studies: full, certificate, percolation, zipf, matched_memory, variable_width, timing' \
      'See README.md for requirements and environment variables.'
    exit 1
    ;;
esac
