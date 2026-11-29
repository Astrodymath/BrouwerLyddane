# data: the source of the EGM2008 constants

`EGM2008_ICGEM_head.gfc` holds the first 60 lines, unchanged, of the EGM2008 coefficient file `EGM2008.gfc` as
distributed by ICGEM, the International Centre for Global Earth Models at GFZ Potsdam
(https://icgem.gfz.de/tom_longtime, row EGM2008). V. Martinusi downloaded it on 26 Nov 2026 and kept the first 60
lines with PowerShell (`Get-Content EGM2008.gfc -TotalCount 60`), so the line ends are CRLF. The full file holds
every coefficient to degree 2190 and is not needed: the package uses only the zonal coefficients of degrees 2 to 5.

What the excerpt holds, and what the package takes from it:

| Line | Content | Used as |
|---|---|---|
| 1–4 | the reference of the model (Pavlis et al., EGU 2008) | – |
| 9 | `earth_gravity_constant 0.3986004415E+15` [m³/s²] | mu = 398600.4415 km³/s² |
| 10 | `radius 0.63781363E+07` [m] | re = 6378.1363 km |
| 13 | `norm fully_normalized` | J_n = −√(2n+1) C̄n0 |
| 14 | `tide_system tide_free` | the default `tide = 'free'` |
| 23, 26, 30, 35 | `gfc n 0` for n = 2, 3, 4, 5: C̄20, C̄30, C̄40, C̄50 | J2 … J5 |

Test T9.0 of `tests/run_tests.m` reads this file and checks that the constants of `bl_options` are the ones it
holds (J2 … J5 to the last bit, mu and re to 1 eps, and the tide system).

The zero-tide J2 of `bl_options('tide', 'zero')` is not in this file. It is C̄20 − 4.1736e-9, the difference
between the zero-tide and the tide-free C̄20 that the IERS Conventions give for EGM2008 (Petit and Luzum 2010,
Chapter 6, Sec. 6.2.2: "In the case of EGM2008, the difference between the zero-tide and tide-free value of C20 is
−4.1736×10−9."). The difference is given there to five digits.

## Sources

- Pavlis, N. K., Holmes, S. A., Kenyon, S. C., and Factor, J. K. (2012). The development and evaluation of the Earth
  Gravitational Model 2008 (EGM2008). Journal of Geophysical Research: Solid Earth 117, B04406.
  doi:10.1029/2011JB008916
- Ince, E. S., Barthelmes, F., Reißland, S., Elger, K., Förste, C., Flechtner, F., and Schuh, H. (2019). ICGEM – 15
  years of successful collection and distribution of global gravitational models, associated services, and future
  plans. Earth System Science Data 11, 647–674. doi:10.5194/essd-11-647-2019
- Petit, G., and Luzum, B. (eds.) (2010). IERS Conventions (2010). IERS Technical Note No. 36. Chapter 6,
  Geopotential (version of 1 February 2018), Sec. 6.2.2, Treatment of the permanent tide.
  https://marees.obspm.fr/content/chapter6/icc6.pdf

The coefficient file is NGA's EGM2008, redistributed by ICGEM; its header points to the NGA site
(earth-info.nima.mil, now earth-info.nga.mil). The NGA files themselves (`EGM2008_to2190_TideFree`,
`EGM2008_to2190_ZeroTide`) could not be opened from our machines on 26 Nov 2026, so they were not compared.
