# Notice for bl_numpy.py

`bl_numpy.py` is a modified work of Orekit, distributed under the Apache License, Version 2.0 (full text:
`LICENSE-APACHE-2.0.txt` in this folder), not under the BSD license of the BrouwerLyddane toolbox.

- **Original work.** Orekit, class `org.orekit.propagation.analytical.BrouwerLyddanePropagator` and its inner
  class `BLModel` (the "Lyddane-variable" form of Orekit 12.2 and later; develop branch, 2026), and the fixed-point
  osculating-to-mean converter. Orekit is Copyright 2002-2026 CS GROUP and contributors. Its NOTICE file begins:
  "OREKIT / Copyright 2002-2026 CS GROUP / This product includes software developed by CS GROUP
  (https://www.cs-soprasteria.com/en/)". Source: https://gitlab.orekit.org/orekit/orekit (mirror
  https://github.com/CS-SI/Orekit).
- **Changes.** The formulas were transcribed into Python (numpy); only the zonal model is kept; five coefficients
  are changed (listed in the header of `bl_numpy.py`, `variant='corrected'`, the default; `variant='orekit'` keeps
  Orekit's coefficients); the inclination is recovered as 2 asin(min(hypot(s1, s2), 1)).
- **Use.** Reference code of check 1B (items C1, C7) and of `phipps_option.py`. It is not part of the MATLAB toolbox
  and no part of the toolbox is derived from it.
