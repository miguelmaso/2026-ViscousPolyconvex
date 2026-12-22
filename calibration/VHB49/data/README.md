# Experimental testing of VHB 4910

The uniaxial tests (`Hossain_2012`) have been obtained from [[1]](#1) with the help of the tool described in [[2]](#2).
They are gathered in two different datasets, depending on the experiment type.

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

## Storage modulus

Shear storage modulus at 23 °C from [[3]](#3), used by `Calibration_3branches.jl`. See [Molberg_2009](Molberg_2009/README.md). Fields:
- id
- freq
- storage

## References

<a id="1">[1]</a> M. Hossain, D. Khoi Vu and P. Steinmann, Experimental study and numerical modelling of VHB 4910 polymer, Computational Materials Science, 2012, vol 59, p. 65-74, [10.1016/j.commatsci.2012.02.027](https://doi.org/10.1016/j.commatsci.2012.02.027)

<a id="2">[2]</a> Ankit Rohatgi, Web Plot Digitizer v5.2, [https://automeris.io](https://automeris.io)

<a id="3">[3]</a> M. Molberg, Y. Leterrier, C. J. G. Plummer, C. Walder, C. Löwe, D. M. Opris, F. A. Nüesch, S. Bauer and J.-A. E. Månson, Frequency dependent dielectric and mechanical behavior of elastomers for actuator applications, Journal of Applied Physics, 2009, vol 106, 054112, [10.1063/1.3211957](https://doi.org/10.1063/1.3211957)
