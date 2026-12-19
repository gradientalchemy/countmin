#!/bin/bash
# Emit fixed-seed percolation and clean present-key error jobs.
B=$BIN_DIR
O=$OUT_DIR
PTS="S1:3:2:0.2:0.1:400000:3 S2:3:2:0.3:0.1:400000:3 Q6:3:2:0.2:0.5:300000:3 N1:3:2:0.25:0.5:300000:3 N3:2:2:0.75:0.5:300000:3 N2:3:3:0.4:0.5:40000:5 Q3:2:2:0.1:0.5:300000:3"
if [ "${1:-}" = smoke ]; then
  echo "$B/cavity_picard 3 2 0.2 0.1 20000 400 64 16120011 > $O/smoke_solver_S1.txt"
  echo "$B/cu_mixed 100000 3 10000 20000 2 2 16121010 > $O/smoke_direct_S1.txt"
  exit 0
fi
i=0
for P in $PTS; do
  IFS=: read nm d ch a g NS ns <<<"$P"
  i=$((i + 1))
  for k in $(seq 1 $ns); do echo "$B/cavity_picard $d $ch $a $g $NS 400 64 161200$((i * 10 + k)) > $O/supercritical/solver_${nm}_s$k.txt"; done
  for M in 1000000 200000; do
    n1=$(python3 -c "print(round($g*$M))")
    nh=$(python3 -c "print(round($a*$M))")
    seed=161210$((i * 10))
    [ $M = 200000 ] && seed=161220$((i * 10))
    tr=6
    [ $M = 200000 ] && tr=20
    echo "$B/cu_mixed $M $d $n1 $nh $ch $tr $seed > $O/supercritical/direct_${nm}_m$M.txt"
  done
done
for a in "2 0.5" "2 1.0" "3 0.5" "3 1.0"; do
  set -- $a
  n1=$(python3 -c "print(round($2*1000000))")
  seed=1613$1$(echo $2 | tr -d .)
  echo "$B/cu_mixed 1000000 $1 $n1 0 1 8 $seed > $O/clean_ce/direct_d$1_g$2.txt"
done
echo "$B/cu_mixed 1000000 2 1000000 0 1 40 16139001 > $O/clean_ce/direct_d2_g1.0_more.txt"
echo "$B/cu_mixed 1000000 3 500000 0 1 40 16139002 > $O/clean_ce/direct_d3_g0.5_more.txt"
echo "(for a in '2 0.5' '2 1.0' '3 0.5' '3 1.0'; do set -- \$a; for G in 400 1600; do $B/clean_ce \$1 \$2 \$G 50; done; done) > $O/clean_ce/clean_ce_repr.txt"
# P1 cross-check (d=3, alpha=.1, beta=.16, Lambda=200, m_base=48000; B=192,000 bytes)
echo "$B/cu_mixed 96000 3 8064000 4800 320 4 16140001 > $O/p1_check/cu16_p1.txt"
echo "$B/cu_mixed 48000 3 8064000 4800 320 4 16140002 > $O/p1_check/cu32_p1.txt"
echo "$B/cu_mixed 67200 3 8064000 0 1 4 16140003 > $O/p1_check/sep16_p1.txt"
echo "$B/cu_mixed 134400 3 8064000 0 1 4 16140004 > $O/p1_check/sep8_p1.txt"
echo "$B/cu_mixed 126464 3 8064000 4800 320 4 16140005 > $O/p1_check/cu8ovf_equiv_p1.txt"
