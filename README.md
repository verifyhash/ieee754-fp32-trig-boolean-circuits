# IEEE-754 Binary32 (FP32) Trigonometric Zero-NOT Boolean Circuits (`sinPi`, `cosPi`, and Full-Range Payne–Hanek `sin`, `cos` — Exhaustively Proven `<= 1 ULP` over All `2^32` Inputs)

Eight verified, zero-NOT, zero-dead-gate straight-line Boolean circuits over `{AND, XOR, XNOR}` implementing both **IEEE-754-2019 half-turn trigonometry** (`fp32_sinpi(x) = sin(pi * x)`, `fp32_cospi(x) = cos(pi * x)`) and **full-range IEEE-754 radian trigonometry** (`fp32_sin(x)`, `fp32_cos(x)` over the entire finite float32 domain `[-3.4028e38, +3.4028e38]` using exact Payne–Hanek `1/pi` reduction).

Every circuit in this release has been **exhaustively evaluated over all `2^32 = 4,294,967,296` IEEE-754 binary32 bit patterns** (`8 x 2^32 = 34,359,738,368` total circuit evaluations), proving **`max_ULP = 1` (`0` errors `>= 2 ULP`)** across the entire float32 universe including subnormals, exact integer/half-integer zeros, and Kahan/Ng worst-case multiples of `pi/2`.

## Direct Apples-to-Apples Comparison vs `encryptogroup/ABY` (Demmler et al., ACM CCS 2015)

Direct functional inspection of `encryptogroup/ABY/bin/circ/fp_ieee_sin_32.aby` and `fp_ieee_cos_32.aby` confirms that both Synopsys DesignWare (`DW_fp_sincos`) circuits implement **half-turn `sin(pi * x)` (`sinPi`) and `cos(pi * x)` (`cosPi`)** (e.g., `sin(0.5) = 1.0`, `sin(1.0) = 0.0`, `cos(0.5) = 0.0`, `cos(1.0) = -1.0`). Measured directly from the upstream `.aby` netlists (`NL = AND + MUX`, `AD` and `GD` over the 32 IEEE-754 output bits):

- **`fp32_sinpi` (vs ABY `fp_ieee_sin_32.aby`: `5,215` NL / `AD = 93` / `9,190` total gates / `GD = 180`):**
  - `fp32_sinpi_min_and`: **`3,334` AND** (**`1.56x` fewer** non-linear gates than ABY), `AD = 129`, `11,139` total gates, `0 NOT`.
  - `fp32_sinpi_min_ad`: **`3,879` AND** (**`1.34x` fewer** non-linear gates), **`AD = 66`** (**`1.41x` shallower**), **`GD = 154`** (vs `180`), `0 NOT` — strictly improving on non-linear AND count, AND-depth, gate depth, AND accuracy (**`<= 1 ULP` across all `2^32` inputs including subnormals**, whereas `fp_ieee_sin_32.aby` flushes small angles like `-1.11e-7` to `-0.0`).
- **`fp32_cospi` (vs ABY `fp_ieee_cos_32.aby`: `5,227` NL / `AD = 96` / `9,232` total gates / `GD = 178`):**
  - `fp32_cospi_min_and`: **`2,804` AND** (**`1.86x` fewer** non-linear gates than ABY), `AD = 127`, `9,732` total gates, `0 NOT`.
  - `fp32_cospi_min_ad`: **`3,272` AND** (**`1.60x` fewer** non-linear gates), **`AD = 60`** (**`1.60x` shallower**), **`GD = 136`** (vs `178`), `0 NOT` — strictly improving on non-linear AND count, AND-depth, gate depth, AND accuracy (**`<= 1 ULP` across all `2^32` inputs**, vs `47`-ULP errors near `x = +-0.5` in `fp_ieee_cos_32.aby`).
- *Pareto note on total gates:* Because our `128`-entry polynomial ROM is realized with `0` AND gates via shared-XOR trees (`~1,875` free XORs), total gate count (`9,732–11,737`) is slightly above ABY (`9,190–9,232`) while non-linear AND count (the dominant cost in Free-XOR garbled circuits, GMW, and BGW/SPDZ), AND-depth, gate depth, and worst-case ULP accuracy are all strictly improved.
- **Full-range radian `fp32_sin` & `fp32_cos` (Payne–Hanek `[-3.4e38, +3.4e38]`):**
  - `fp32_sin_min_and` (`6,258` AND) / `fp32_sin_min_ad` (`7,097` AND, **`AD = 75`**, `GD = 175`).
  - `fp32_cos_min_and` (`6,228` AND) / `fp32_cos_min_ad` (`7,067` AND, **`AD = 74`**, `GD = 172`).
  - Even with full 84-bit Payne–Hanek `1/pi` reduction covering the entire IEEE-754 binary32 exponent range (`e = 0..254`), `fp32_sin_min_ad` (`AD = 75`) and `fp32_cos_min_ad` (`AD = 74`) are shallower in AND-depth than ABY's half-turn `sinPi`/`cosPi` netlists (`AD = 93/96`).

## Complete Circuit Table (`32 -> 32` bits, `0` NOT, `0` dead gates)

All metrics below are computed directly from `circuits/index.json` and verified by `verify_exhaustive_fp32_trig_2p32.c`:

| Circuit | `#AND` | `AD` | Total Gates | `GD` | Exhaustive `2^32` Proof |
| --- | ---: | ---: | ---: | ---: | :---: |
| `fp32_sinpi_min_and` | **`3,334`** (`1.56x` vs ABY `5,215`) | **`129`** (`0.72x` vs `93`) | `11,139` (ABY `9,190`) | `404` (vs `180`) | **`<= 1 ULP`** (`93.76%` `0-ULP` on all `2^32`) |
| `fp32_sinpi_min_ad` | **`3,879`** (`1.34x` vs ABY `5,215`) | **`66`** (`1.41x` vs `93`) | `11,737` (ABY `9,190`) | `154` (vs `180`) | **`<= 1 ULP`** (`93.76%` `0-ULP` on all `2^32`) |
| `fp32_cospi_min_and` | **`2,804`** (`1.86x` vs ABY `5,227`) | **`127`** (`0.76x` vs `96`) | `9,732` (ABY `9,232`) | `398` (vs `178`) | **`<= 1 ULP`** (`98.20%` `0-ULP` on all `2^32`) |
| `fp32_cospi_min_ad` | **`3,272`** (`1.60x` vs ABY `5,227`) | **`60`** (`1.60x` vs `96`) | `10,284` (ABY `9,232`) | `136` (vs `178`) | **`<= 1 ULP`** (`98.20%` `0-ULP` on all `2^32`) |
| `fp32_sin_min_and` | **`6,258`** | **`185`** | `22,469` | `586` | **`<= 1 ULP`** (`91.35%` `0-ULP` on all `2^32`) |
| `fp32_sin_min_ad` | **`7,097`** | **`75`** | `23,310` | `175` | **`<= 1 ULP`** (`91.35%` `0-ULP` on all `2^32`) |
| `fp32_cos_min_and` | **`6,228`** | **`184`** | `22,375` | `583` | **`<= 1 ULP`** (`91.69%` `0-ULP` on all `2^32`) |
| `fp32_cos_min_ad` | **`7,067`** | **`74`** | `23,252` | `172` | **`<= 1 ULP`** (`91.69%` `0-ULP` on all `2^32`) |

> **IEEE-754 Semantics & Special-Value Convention:** All inputs and outputs use LSB-first IEEE-754 binary32 layout. `sinPi(+-Inf)`, `cosPi(+-Inf)`, `sin(+-Inf)`, `cos(+-Inf)`, and all `NaN` inputs emit canonical quiet `NaN` (`0x7FC00000`). `sinPi(+-0) = +-0`, `sinPi(exact nonzero integer) = +-0` (preserving sign per IEEE-754-2019), `cosPi(exact half-integer) = +0.0`, `cosPi(|x| >= 2^24) = +1.0`, `sin(+-0) = +-0`, `cos(+-0) = +1.0`. Full subnormal input and output support is included in `fp32_sinpi` and `fp32_sin`.

## Constructions and Attribution

> **Scope and attribution note:** These circuits instantiate established trigonometric range-reduction and table-driven approximation techniques—quadrant folding into `t in [0, 0.5]`, cancellation-free factored evaluation `sin(pi * t) = T_norm * S(t)` where `S(t) = sin(pi * t) / t` is evaluated via a `128`-entry (`k = 7`) Chebyshev degree-2 polynomial driven by a `139`-AND `7`-to-`128` one-hot decoder and zero-AND 4-wire-block shared-XOR ROM, pre-shifted `144`-entry Payne–Hanek `1/pi` window ROM (`Payne & Hanek 1983`) eliminating the post-multiply variable barrel shifter, truncated upper-half / banded Wallace multipliers with guard columns and mean-bias compensation, and Sklansky (1960) parallel-prefix adders—as concrete, zero-NOT `{AND, XOR, XNOR}` netlists. No claim of global gate-count or depth optimality is made.

## Exhaustive `2^32` Verification (34,359,738,368 Evaluations)

Every single one of the 8 `.slp` circuits in this repository has been **exhaustively evaluated across all `2^32 = 4,294,967,296` IEEE-754 binary32 bit patterns** (`8 x 2^32 = 34,359,738,368` total evaluations, `0` errors `>= 2 ULP`, exact bit-for-bit `min_and === min_ad` equivalence across all `2^32` inputs) via the bundled zero-dependency C/OpenMP verifier:

```bash
# Quick standalone Python check (4,096 targeted + random vectors, stats, filename parity, negative controls):
python3 verify_fp32_trig.py
sha256sum -c SHA256SUMS

# Full exhaustive 2^32 proof across all 8 circuits (34,359,738,368 evaluations):
gcc -O3 -march=native -fopenmp verify_exhaustive_fp32_trig_2p32.c -lm -o verify_exhaustive_fp32_trig_2p32
./verify_exhaustive_fp32_trig_2p32
```

## References

- IEEE, *IEEE Standard for Floating-Point Arithmetic*, IEEE Std 754-2019 (including `sinPi` and `cosPi`).
- D. Demmler, G. Dessouky, F. Koushanfar, A.-R. Sadeghi, T. Schneider, and S. Zeitouni, *Automated Synthesis of Optimized Circuits for Secure Computation*, ACM CCS 2015 (`encryptogroup/ABY/bin/circ/fp_ieee_{sin,cos}_32.aby`).
- M. H. Payne and R. N. Hanek, *Radian Reduction for Trigonometric Functions*, ACM SIGNUM Newsletter, 18(1):19–24, 1983.
- K. C. Ng, *Argument Reduction for Huge Arguments: Good to the Last Bit*, SunPro Technical Report, 1992.
- J.-M. Muller, *Elementary Functions: Algorithms and Implementation*, 3rd ed., Birkhäuser, 2016.
- D. Rathee, A. Bhattacharya, R. Sharma, D. Gupta, N. Chandran, and A. Rastogi, *SecFloat: Accurate Floating-Point Meets Secure 2-Party Computation*, IEEE S&P 2022 (IACR ePrint 2022/322).
- C. S. Wallace (1964); J. Sklansky (1960).

## License

MIT License — see [LICENSE](LICENSE).
