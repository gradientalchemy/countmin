# Directed rounding: why the certificate needs a specific compiler configuration

The certified brackets (Table 1 of the paper) are rigorous only if every floating-point operation is rounded in the direction its role requires: down for a lower bound, up for an upper bound. `src/certificate/cert_brackets.c` switches the rounding mode with `fesetround(FE_DOWNWARD)` / `fesetround(FE_UPWARD)` before each such operation, and evaluates every transcendental function with MPFR at 128 bits in the required direction.

The compiler must therefore not move or merge arithmetic across `fesetround` calls, and must not fuse a multiply and an add, which would merge two directed roundings into one.

## Accepted configurations

| Compiler | Flags | Status |
|---|---|---|
| clang (Apple clang 21, Ubuntu clang 18) | `-O2 -ffp-model=strict` | accepted; default of `reproduce.sh` when clang is available |
| GCC 13 | `-O0 -std=gnu11 -frounding-math -ffp-contract=off -fno-fast-math` | accepted; default when clang is not available |
| GCC 13 | `-O2 -frounding-math -ffp-contract=off` | **REJECTED** (see below) |
| any | `-ffast-math`, `-Ofast` | refused by `reproduce.sh` |

## The mandatory self-test

Before the certificate is built, `reproduce.sh` compiles `src/certificate/fenv_test.c` with **the same compiler and flags** and runs it. The test computes `1/3` and `0.1*0.7+1` once under downward and once under upward rounding, from `volatile` operands, and requires both pairs to differ (`ok=1 ok2=1`). If the test fails, the build stops with exit code 3 and no bound is produced. `reproduce.sh` also refuses GCC builds at any optimisation level above `-O0`.

The full run (`./reproduce.sh certificate`) then runs `src/certificate/adversarial.sh`, which checks:
- that the binary contains no fused multiply-add instructions;
- that seven invalid inputs abort without printing a bound;
- that the -O0 and chosen builds give bit-identical endpoints;
- that a mutant with every directed-rounding switch replaced by round-to-nearest produces endpoints strictly **inside** the certified ones, so directed rounding is active and outward.

## The rejected GCC -O2 configuration (documented evidence)

On Ubuntu 24.04 (x86_64) with GCC 13.3, `-O2 -frounding-math -ffp-contract=off`:
- **The self-test fails.** `fenv_test` printed `ok=1 ok2=0`: GCC computed `a*b+1` once and reused it across the `fesetround` call. This is GCC's documented incomplete support of `-frounding-math` (GCC bug 34678).
- **The -O0 and -O2 builds of the certificate disagree.**
- **The certificate's outputs are unsafe.** At all 15 points L_N was still bit-identical to the reference, but U_SK and U_CMS were 2·10⁻¹⁶ to 3·10⁻¹⁵ (relative) **below** the certified values, which is the unsafe direction. One printed decimal differed in its last digit (U_SK at the submerged point).

On the same machine, GCC 13.3 at `-O0 -frounding-math` and clang 18.1.3 at `-O2 -ffp-model=strict` both passed the self-test, the unit tests and the mutation test. They reproduced all 45 certified endpoints bit for bit against the reference run (Apple clang 21, arm64, MPFR 4.2.2). MPFR 4.2.1 was used on the Linux machine.

## What remains trusted

- IEEE-754 directed rounding as implemented by the processor.
- The compiler honouring the floating-point environment. This is tested here, not proved.
- The correctness of MPFR and GMP.
- The mathematics of Theorems 2 and 8 and Supplement S7–S8.
