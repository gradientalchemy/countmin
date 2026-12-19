#!/bin/bash
# Emit fixed-seed Zipf profile, solver and simulation jobs.
B=$BIN_DIR
O=$OUT_DIR
case "${1:-main}" in
  profiles)
    echo "$B/profile limit 0.8 1 100000 > $O/profile_limit_s0.8_L1.txt"
    for e in 14 16 18 20 22; do
      m=$((1 << e))
      echo "$B/profile finite 0.8 1 1000 $m > $O/profiles/finite_m$m.txt"
    done
    ;;
  smoke)
    echo "$B/profile limit 0.8 1 1000 > $O/smoke_profile.txt && $B/cavity_mt 3 $O/smoke_profile.txt 100 20000 200 200 23121001 > $O/smoke_solver.txt"
    echo "$B/zipf_cu iid 16384 3 0.8 1 0 4 23121401 > $O/smoke_sim.txt"
    ;;
  main)
    # (1) limit solver: M ladder x 8 seeds, N=400k particles, G=400 time steps, Nmax=400 levels
    i=0
    for M in 10 30 100 300 1000 3000 10000 100000; do
      i=$((i + 1))
      for k in 1 2 3 4 5 6 7 8; do
        echo "$B/cavity_mt 3 $O/profile_limit_s0.8_L1.txt $M 400000 400 400 23120$i$k > $O/solver/lim_M${M}_N400k_G400_s$k.txt"
      done
    done
    # discretisation / particle-count checks at M=10000
    for k in 1 2 3 4; do
      echo "$B/cavity_mt 3 $O/profile_limit_s0.8_L1.txt 10000 400000 800 400 23129$k > $O/solver/lim_M10000_N400k_G800_s$k.txt"
      echo "$B/cavity_mt 3 $O/profile_limit_s0.8_L1.txt 10000 1600000 400 400 23128$k > $O/solver/lim_M10000_N1600k_G400_s$k.txt"
    done
    # (2) direct simulation: iid mixed-Poisson design (exact limit profile in expectation) and Poissonized Zipf
    for e in 14 16 18 20 22; do
      m=$((1 << e))
      tr=$(((1 << 24) / m))
      [ $tr -gt 400 ] && tr=400
      [ $tr -lt 16 ] && tr=16
      for blk in 1 2 3 4; do
        echo "$B/zipf_cu iid $m 3 0.8 1 0 $tr 2312$e$blk > $O/sim/iid_m${m}_M0_b$blk.txt"
        echo "$B/zipf_cu iid $m 3 0.8 1 100 $tr 2313$e$blk > $O/sim/iid_m${m}_M100_b$blk.txt"
        echo "$B/zipf_cu zipf $m 3 0.8 1 0 $tr 2314$e$blk > $O/sim/zipf_m${m}_M0_b$blk.txt"
        echo "$B/zipf_cu zipf $m 3 0.8 1 1000 $tr 2315$e$blk > $O/sim/zipf_m${m}_M1000_b$blk.txt"
      done
    done
    # (3) solver on the exact finite-m expected profile (truncated at M=1000): identification at fixed m
    for e in 14 16 18 20 22; do
      m=$((1 << e))
      for k in 1 2 3 4; do
        echo "$B/cavity_mt 3 $O/profiles/finite_m$m.txt 1000 400000 400 400 2316$e$k > $O/solver/fin_m${m}_M1000_s$k.txt"
      done
    done
    ;;
esac
