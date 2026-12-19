# Reproducibility package

Code and reference outputs for *Exact Large-System Error of Conservative-Update Count-Min Sketches* and its supplement.

The package reproduces the following results from source code and fixed seeds.
- the certified limit brackets, computed with directed rounding and MPFR;
- the cavity fixed point at loads where repeated keys percolate;
- the Zipf limit value;
- the clean present-key error;
- the matched-memory design study;
- the variable-width study;
- optionally, the running-time comparison, which is hardware-dependent.

The [results map](RESULTS_MAP.md) lists the commands, output files and comparison policies, including the archived values that require historical measurements.

## Requirements

- **C compiler.** clang or GCC. For the certified computation: clang with `-ffp-model=strict` (used by default when clang is present), or GCC at `-O0 -frounding-math`. **GCC at -O2 is rejected**: it does not preserve the rounding mode (see `ROUNDING.md`).
- **MPFR and GMP** (development headers), only for the certificate.
  - macOS: `brew install mpfr gmp`; the Homebrew prefix is detected automatically.
  - Debian/Ubuntu: `apt-get install libmpfr-dev libgmp-dev`.
  - Elsewhere: set `MPFR_PREFIX`.
- **Bash and Python 3.8 or later.** The Python scripts use only the standard library.
- **curl and unzip** for MovieLens setup. See [data instructions](DATA.md).
- **objdump or otool** for the certificate instruction scan.

Tested on:
- macOS 27 (arm64): Apple clang 21, MPFR 4.2.2, GMP 6.3.0, Python 3.14;
- Ubuntu 24.04 (x86_64): clang 18.1.3 and GCC 13.3, MPFR 4.2.1, GMP 6.3.0, Python 3.12.

## Quick start

```sh
./reproduce.sh check
./reproduce.sh smoke
data/fetch_movielens.sh
./reproduce.sh full
./reproduce.sh verify
./reproduce.sh tables
```

`check` runs the rounding self-test and interval unit tests. `smoke` exercises
the certificate, percolation and Zipf programs, and one matched-memory job
without downloading data. `full` runs all numerical modules except the timing
study. It requires the MovieLens trace.

Run individual modules with `./reproduce.sh certificate`, `percolation`,
`zipf`, `matched_memory`, or `variable_width`. The optional
`./reproduce.sh timing` reports hardware-dependent timings and compares
54 seeded error estimates with `expected/timing/values.json`.

| Variable | Purpose |
| --- | --- |
| `JOBS` | Parallel workers, default 4 |
| `OUT` | Output directory, default `out/` within this repository |
| `CERT_CC`, `CERT_CFLAGS` | Certificate compiler and flags |
| `CC` | Compiler for the other C programs |
| `MPFR_PREFIX` | Installation prefix for MPFR and GMP |
| `MOVIELENS_TRACE` | Path to a prepared trace, default `data/ml_trace_movieids_dense.txt` |

## What `verify` checks

- **Certificate.** All 45 certified endpoints are bit-identical (hexadecimal) to the reference. Every certified lower bound lies below the ODE reference. The adversarial checks pass: no FMA, invalid inputs abort, -O0 and the chosen build are identical, and the round-to-nearest mutant lies strictly inside.
- **Percolation and Zipf modules.**
  - On the reference platform (macOS/arm64) every output file is byte-identical to the reference.
  - Elsewhere the Monte Carlo sample paths differ, because these programs draw random variates through the C library's `exp`/`log`/`pow`. The estimates selected by the verifier must agree with the reference within four combined standard errors. On Ubuntu 24.04/x86_64 the largest |z| was 1.00 (percolation) and 0.32 (Zipf).
- **Matched-memory and variable-width studies.** Every simulator record (689 and 252 jobs) is identical to the reference, excluding wall time, memory and update-loop timing fields. The independent-oracle outputs are byte-identical. Summaries and the κ\*/e\* inversion agree to 10⁻⁹ relative.
- **Tables.**
  - The tables computed from deterministic programs (Table 1, Table 3 / S6, S5, S7) must be identical to those typeset in the paper on every platform.
  - The Monte Carlo tables (Table 2, S3, S4 and the numbers derived from them) are identical on the reference platform, and differ at the level of their standard errors elsewhere.

## Layout

```
reproduce.sh             single entry point
configs/                 bracket_points.json: the 15 points of Table 1 (and the bracket values used for the kappa* inversion)
src/certificate/         certified brackets (C, MPFR), rounding self-test, unit tests, ODE reference, adversarial checks
src/percolation/         cavity solver, finite-m simulator, clean present-key formula; job list with seeds
src/zipf/                Zipf profiles, multi-type cavity solver, Zipf simulator; job list with seeds
src/matched_memory/      matched-memory simulator, independent oracle simulator, clean ODE, kappa*/e* inversion, analysis
src/variable_width/      simulator with the variable-width (8-bit + overflow) arm, analysis
src/timing/              opt-in running-time study (hybrid solver vs direct simulation)
scripts/                 verify.py, make_tables.py, runjobs.py
data/                    MovieLens download and trace construction (data not included)
expected/                reference outputs of the paper's runs, reference tables, SHA256SUMS
```

## Implementation notes

The simulators take the MovieLens trace path from `MOVIELENS_TRACE`.
The Zipf profile calculation skips Poisson terms whose means are far beyond
the largest retained count. A Chernoff bound puts the skipped mass below
exp(−800), which underflows in double precision. Leaving out these terms also
avoids an out-of-range conversion to `int`.

The table generator rounds Table 1 endpoints outward from their decimal
strings. Supplementary Table S1 preserves the full-precision bounds.
In Table 2 and Supplementary Table S2, standard errors below
5 × 10⁻⁶ print as (<10⁻⁵).

## Citation and licence

See [CITATION.cff](CITATION.cff) for citation metadata and [LICENSE](LICENSE)
for the current licensing status. The MovieLens dataset is distributed by
GroupLens under its own terms. See [DATA.md](DATA.md) for the dataset citation.
