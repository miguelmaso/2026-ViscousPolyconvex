# Molberg et al. (2009): storage modulus of VHB 4910 at 23 °C

Oscillatory shear between parallel plates, 23 °C, 0.8 mHz to 80 Hz, measured isothermally (no time-temperature superposition).
The paper reports the tensile modulus Y' = 3G' through the fit Y' = A0 + P f^b (Eq. 6, Table III). For VHB below 2 Hz:

| A0 [Pa] | P [Pa/Hz^b] | b |
|---|---|---|
| 46 282 | 290 205 | 0.423 |

The CSV samples G' = Y'/3 at 25 log-spaced frequencies between 1 mHz and 1 Hz (8 per decade).
These are points of the published fit, not the raw measurements.

Fields: `id`, `freq` [Hz], `storage` [Pa].

## Calibration

Loss: the cycles of Hossain et al. (2012) and the DMA have the same total weight. The DMA residual is relative at each frequency.

| Parameter | Estimate | 95 % interval | Rel. error [%] | Sensitivity |
|---|---|---|---|---|
| μe [kPa] | 13.4 | ± 0.09 | 0.7 | 1278.6 |
| μ1 [kPa] | 11.5 | 7.99 – 15.0 | 30.4 | 78.6 |
| τ1 [s]   | 161  | 125 – 192 | 20.9 | 7.4 |
| μ2 [kPa] | 21.2 | 15.4 – 28.0 | 29.6 | 42.7 |
| τ2 [s]   | 7.34 | 5.67 – 9.64 | 27.0 | 13.6 |
| μ3 [kPa] | 66.7 | 53.2 – 80.2 | 20.3 | 32.1 |
| τ3 [s]   | 0.461 | 0.428 – 0.490 | 6.7 | 20.5 |

R² = 0.975 on the cycles (0.977 with two branches); rms error of G' = 3.2 %.
Intervals: 200 bootstrap replicates over the cycles, with the DMA modulus rescaled by an assumed 10 % scatter.

The fast branch depends on the upper frequency of the fit:

| f_max [Hz] | μ3 [kPa] | τ3 [s] | rms error of G' [%] |
|---|---|---|---|
| 0.5 | 50.6 | 0.733 | 2.4 |
| **1** | **66.7** | **0.461** | **3.2** |
| 2 | 88.0 | 0.281 | 4.2 |
| 5 | 137.2 | 0.122 | 6.1 |

Reference: M. Molberg et al., Frequency dependent dielectric and mechanical behavior of elastomers for actuator applications,
Journal of Applied Physics 106, 054112 (2009), https://doi.org/10.1063/1.3211957
