# Experimental testing of VHB 4910

The CSV data files in this respository have been obtained from [[1]](#1) with the help of the tool described in [[2]](#2).
The experiments are gathered in two different datasets, depending on the experiment type.

## Quasi-static loading

The experiments contained in the quasi-static dataset have the following fields:
- id
- stretch
- stress

## One-cycle loading-unloading

The experiments contained in the cyclic loading dataset have the following fields:
- id
- stretch
- stress
- rate

## Liao et al. (2020): time-temperature superposition at 20 °C

At 20 °C the cyclic tests of [[3]](#3) only span 0.03-0.1 1/s, too slow to identify relaxation times below 1 s.
The script `Liao_2020/tts_shift.py` maps the 0 °C tests onto the reference temperature T0 = 293.15 K by
time-temperature superposition (stretch rate multiplied by a_T, stress multiplied by b_T = T0/T),
so they become equivalent tests at about 0.57-1.9 1/s:

| File | Content |
|---|---|
| `Liao_2020/cyclic-loading-tts-293.csv` | 20 °C (ids 116-118, 126, 127) + shifted 0 °C (ids 103-105, 114, 115), whole curves |
| `Liao_2020/cyclic-loading-tts-293-lambda2.csv` | Same tests, curves beyond λ = 2 cut to their loading branch up to λ ≈ 2 |

Columns: `id, temp, rate, stretch, stress` (already at T0, read by `UniaxialCyclicLoadingTest`) plus `temp_exp, rate_exp, aT, bT` for traceability.

The shift factor follows the WLF equation about the glass transition with the universal constants
C1g = 17.44, C2g = 51.6 K, using Tg as an effective parameter. The 0 °C and 20 °C rate windows of Liao do not
overlap, so a_T(0 °C) cannot be read from the data directly. It was therefore fitted jointly with the three
Maxwell branches of `Calibration.jl` (λ ≤ 2 dataset, log-parametrised ParticleSwarm + Nelder-Mead, 4 seeds):

| a_T(0 °C) | 5 | 10 | 15 | **18.9** | 25 | 40 | 58 | 100 |
|---|---|---|---|---|---|---|---|---|
| normalized MSE (branches re-fitted) | 1.1e-2 | 1.7e-3 | 5.2e-4 | **4.1e-4** | 5.1e-4 | 8.5e-4 | 9.4e-4 | 1.1e-3 |

The default Tg = 215.59 K (-57.6 °C) reproduces a_T(0 °C) = 18.9, consistent with Liao's single 40 °C/20 °C overlap
(a_T(40 °C) ≈ 0.14, against 0.12 from this law). The DSC value Tg = -40 °C [[4]](#4), which also matches the
24/40/50 °C overlaps of [[5]](#5) (best fit Tg ≈ -36 °C, a different laboratory and batch), gives a_T(0 °C) = 58
and a worse, non-unique fit. Regenerate with `python3 tts_shift.py --tg <K> [--max-stretch 2]` to test the sensitivity.

With a_T = 18.9 the branches are τ ≈ 0.024, 0.85, 55 s (μ ≈ 580, 71, 30 kPa). The two slower ones barely change
with respect to the 20 °C-only fit (≈ 1.2 and 65 s). For the fast branch λ̇τ ≈ 0.01-0.05, so its viscosity
η = μτ ≈ 1.4e4 Pa·s is well determined, but the split between μ and τ is weaker: it is supported down to
characteristic times of about 0.1 s.

The -20 °C tests (a_T ≈ 1.4e3, i.e. 40-140 1/s, close to the glass transition) are excluded by default (`--temps`).

## References

<a id="1">[1]</a> M. Hossain, D. Khoi Vu and P. Steinmann, Experimental study and numerical modelling of VHB 4910 polymer, Computational Materials Science, 2012, vol 59, p. 65-74, [10.1016/j.commatsci.2012.02.027](https://doi.org/10.1016/j.commatsci.2012.02.027)

<a id="2">[2]</a> Ankit Rohatgi, Web Plot Digitizer v5.2, [https://automeris.io](https://automeris.io)

<a id="3">[3]</a> Z. Liao, M. Hossain, X. Yao, M. Mehnert and P. Steinmann, On thermo-viscoelastic experimental characterization and numerical modelling of VHB polymer, International Journal of Non-Linear Mechanics, 2020, vol 118, 103263, [10.1016/j.ijnonlinmec.2019.103263](https://doi.org/10.1016/j.ijnonlinmec.2019.103263)

<a id="4">[4]</a> J. Sheng, H. Chen, J. Qiang, B. Li and Y. Wang, Thermal, mechanical, and dielectric properties of a dielectric elastomer for actuator applications, Journal of Macromolecular Science, Part B, 2012, vol 51(10), p. 2093-2104, [10.1080/00222348.2012.659617](https://doi.org/10.1080/00222348.2012.659617)

<a id="5">[5]</a> K. Alkhoury, N. Bosnjak, Y. Wang, H. Lee, S. Nadimpalli and S. A. Chester, Experiments and modeling of the thermo-mechanically coupled behavior of VHB, International Journal of Solids and Structures, 2022, vol 242, 111523, [10.1016/j.ijsolstr.2022.111523](https://doi.org/10.1016/j.ijsolstr.2022.111523)

