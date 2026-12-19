# Map from the paper's results to reproduction commands

**Policies.**
- **EXACT:** bit-identical to the reference in `expected/`.
- **CLOSE:** equal to 10⁻⁹ relative; used for floating-point summaries and ODE values.
- **STATISTICAL:** used for the Monte Carlo cavity solvers and the Zipf simulator. These draw random variates through the C library's `exp`/`log`/`pow`, so their sample paths are bit-identical only on the reference platform (macOS/arm64, where the paper's numbers were produced). Elsewhere the verifier checks percolation unseen-key error and the Zipf summary estimates within four combined standard errors.
- **PRINTED:** the regenerated table is identical to `expected/tables/`, the tables typeset in the paper. This is required for every deterministic table everywhere, and for the Monte Carlo tables on the reference platform.
- **HARDWARE:** depends on the machine; reported, never compared.

Observed results:
- **macOS/arm64:** all exact comparisons pass, tolerance-based comparisons pass, and all nine table files are identical.
- **Linux/x86_64 (Ubuntu 24.04, GCC 13 libm):**
  - The certificate, the matched-memory and variable-width records and summaries, and the oracle outputs are EXACT or CLOSE.
  - 18/49 percolation files and 10/177 Zipf files are byte-identical. All estimates agree STATISTICALLY: the largest |z| is 1.00 for percolation and 0.32 for Zipf.
  - The four deterministic tables are identical. The Monte Carlo tables differ at the level of their standard errors; for example, the Zipf |z| maxima quoted in the paper (1.89, 1.91) come out as 1.83 and 2.00.

`./reproduce.sh verify` applies these policies.

"Paper" means the main article and "Suppl." the supplementary material. `out/` is the output directory.

## Tables

| Result | Module (command) | Output | Policy |
|---|---|---|---|
| Paper Table 1 / Suppl. Table S1: 15 certified brackets L_N, U_SK, U_CMS | `./reproduce.sh certificate` | `out/certificate/brackets.json` (decimal and hex) | EXACT (45/45 endpoints) |
| Paper Table 1 (printed values): the same endpoints rounded outward to three decimals (macro `\TabCertShort` in `tab_cert.tex`); Suppl. Table S1 prints all digits (`\TabCert`) | `./reproduce.sh tables` | `out/tables/tab_cert.tex` | PRINTED |
| Table 1, last column: ODE reference L^ODE (validity check) | `certificate` | `out/certificate/ode_check.json` | CLOSE |
| Paper Table 2 / Suppl. Table S2: cavity fixed point vs simulation at ρ ≥ 1 | `./reproduce.sh percolation` | `out/percolation/supercritical/*`, `supercritical_summary.json` | EXACT on macOS/arm64; STATISTICAL elsewhere |
| Suppl. Table S3: truncated Zipf fixed point (M ladder) | `./reproduce.sh zipf` | `out/zipf/solver/lim_*`, `zipf_limit_summary.json` | EXACT on macOS/arm64; STATISTICAL elsewhere |
| Suppl. Table S4: direct simulation of the Zipf sketch error | `zipf` | `out/zipf/sim/*`, `out/zipf/solver/fin_*` | EXACT on macOS/arm64; STATISTICAL elsewhere |
| Suppl. Table S5: clean present-key error, formula vs simulation | `percolation` | `out/percolation/clean_ce/*` | PRINTED (identical table on both platforms) |
| Paper Table 3 / Suppl. Table S6: matched memory, P1–P4 | `./reproduce.sh matched_memory` (needs MovieLens; see DATA.md) | `out/matched_memory/raw/two_*`, `summary.json` | EXACT per record; summary CLOSE |
| Suppl. Table S7: matched memory, Zipf and MovieLens | `matched_memory` | `out/matched_memory/raw/zipf_*`, `raw/trace_*` | EXACT per record |
| Suppl. Section S14: evidence status of every claim | (text) | — | — |

## Numbers quoted in the text

The derived numbers are produced by `scripts/make_tables.py` as LaTeX macros in `out/tables/macros_*.tex`. Numbers derived from the certificate or the matched-memory study are PRINTED-checked everywhere. Numbers derived from the Monte Carlo solvers (|z| maxima, P(Û=0) range, Zipf values) are PRINTED on macOS/arm64 and STATISTICAL elsewhere.

| Number in the paper | Macro / source | Module |
|---|---|---|
| Bracket widths 0.42–4.34 % (non-submerged), 0.43–2.47 % (d=3, α=0.1 family), 10.645 % (submerged) | `\WidthNonSub*`, `\WidthFam*`, `\WidthSub` from `brackets.json` | certificate |
| Agreement at ρ ≥ 1, \|z\| ≤ 0.82; P(Û=0) from 0.16 to 0.79 | `\SuperZmax`, `\PZeroMin/Max` from `supercritical_summary.json` | percolation |
| "three independent implementations agree within 0.02 % at P1" | `out/percolation/p1_check/*`, `out/matched_memory/raw_oracle/*`, `raw/two_P1_*` | percolation + matched_memory |
| Zipf limit 0.3690 ± 0.0001; 0.36891 ± 0.00006 at m=2²²; drift 0.441 → 0.391; drift ratios 0.734–0.747; \|z\| ≤ 1.89, ≤ 1.91; z = −2.39 at m=2¹⁴ | `\ZipfUE`, `\ZipfIIDbig*`, `\ZipfFirst/Last`, `\ZipfRatio*`, `\ZipfIIDzmax`, `\ZipfProfZmax`; `zipf_limit_summary.json` | zipf |
| κ* ∈ [0.893, 1.099] at P1; e* ∈ [18.29, 27.35] B over 11 points; 11/11, 10/11 classifications | `\KappaPOne*`, `\Estar*`; `out/matched_memory/theory_break_even.json` (input: `configs/bracket_points.json`, see below) | matched_memory (CLOSE) |
| agreement of the two bracket evaluations, 1.3·10⁻³ / 2·10⁻⁹ | `\InvLdiff`, `\InvUdiff` (from `brackets.json` and `configs/bracket_points.json`) | certificate |
| Sep16^eq gap 1.1–6.5 %; P1 136.30 vs 183.77; maximum loads 41,778 / 3,001 / 329 / 349 | `\SepEqGap*`; `out/matched_memory/summary.json` | matched_memory |
| online arms: undercount 1.4–13.8 %, recall ≥ 0.23; Elastic-style overcount 0.7–113.8 %, recall ≥ 0.053; 8-bit CU saturation up to 91.5 %; false win of Sep8_e32 | `out/matched_memory/summary.json`, `report_tables.md` | matched_memory |
| variable-width CU 0.50–0.76× CU16 in 12/12 workloads; overflow metadata 25–34 % of memory | `out/variable_width/summary.json`, `report_tables.md` | variable_width (EXACT records) |
| variable-width update loop 15–46 % slower than CU16 | `update_s` fields | variable_width — **HARDWARE** |
| hybrid-solver values at the submerged point: RK2 K=16000 75.9002 ± 0.0050; direct 75.909–75.911; K=32000 vs K=16000 −0.0376 % with one-run-SE z ≈ −5.72 (descriptive only); K=8000→16000 +0.0587 % | `out/timing/timing_summary.json` (`values`) from `src/timing/analyze_timing.py`; the 54 seeded values are compared with `expected/timing/values.json` | `./reproduce.sh timing` (opt-in) — values compared run by run with the original run, which was made on Linux/x86_64 |
| fixed-K=8000 precision crossovers 0.0413 % (H) and 0.0317 % (O) | `timing_summary.json` (`timing_THIS_machine`), computed from the timings of the machine you run on | **HARDWARE**: the paper's values were measured on the original Linux machine; the analyzer reproduces them exactly from those archived timings |
| speed ratios at particular precision targets (3.4–3.7×, ≥ 5×), quoted in the paper only as figures that do **not** generalise | raw wall times in `timing.json` | **HARDWARE**; archived figures from the original machine, not recomputed by the analyzer |
| crossover 0.0281 % (second machine) and pooled seed scatter z = 0.41 (P1 reruns of the oracle against an earlier run) | — | **NOT REGENERATED** by this package: archived values (the 0.0281 % has no raw timing file; the z = 0.41 compares with an earlier simulator not included here). Both are reported in the paper only as negative or descriptive remarks |
| all peak-memory (RSS) figures | `rss_kb` fields | **HARDWARE** |

## Inputs

- **`configs/bracket_points.json`.** The 15 parameter points of Table 1. Its `*_cert_lower/upper` fields are a **separate, earlier evaluation** of the same brackets, not the certified values of Table 1; those come from `src/certificate`. They are the input of the κ\*/e\* inversion exactly as used for the paper, and agree with Table 1 to within 1.3·10⁻³ (lower) and 2·10⁻⁹ (upper).
- **Seeds.** Every seed is written in the job generators:
  - `src/percolation/jobs.sh`: 1612xxxx–1614xxxx;
  - `src/zipf/jobs.sh`: 2312xxxx–2316xxxx;
  - `src/matched_memory/run_jobs.py`: 1202xxxx; oracle 12026xxx;
  - `src/variable_width/run_jobs.py`: 1302xxxx; oracle 13026xxx;
  - `src/timing/run_timing.py`: 77xxxxxx.
