# Maple session dependence of private/mp_*.m

Two runs of `BL_run_all.mpl` (Maple 2026.2, Windows, the same computer) on byte-identical worksheets, of rc6
(26 Nov 2026, about 02:10 UTC) and of rc8 (about 04:31 UTC), wrote two sets of the 19 `private/mp_*.m`. They are
not byte-identical, but they are the same mathematics. This is why `README_maple.md` says that the Maple files of
two sessions agree in their mathematics and not necessarily byte for byte, while the sympy files are
byte-reproducible.

| File | What it is |
|---|---|
| `mp_session_rc6.zip`, `mp_session_rc8.zip` | the 19 `mp_*.m` of each session, as Maple wrote them on Windows (CR LF) |
| `bytecompare.txt` | byte comparison of the 19 pairs: 12 DIFF, 7 SAME |
| `diff_example_mp_lp_dI.txt` | the first 40 lines of `diff` for one pair: reordered factors and summands and renumbered temporaries only |
| `cmp_mp50.py`, `cmp_mp50_mpmath.txt` | each pair evaluated in 60-digit arithmetic (mpmath, a literal translation of the `.m` code) at 200 random points: they agree to working precision, worst 1.4e-60 of the largest absolute value |
| `cmp_mp.m`, `cmp_mp_double_octave.txt` | the same pairs in double precision (GNU Octave), 20000 random points: the 7 byte-identical files give identical values; the 12 others differ by at most 1.3e-14 of the largest absolute value (mp_lp_dz), the others by at most 3.3e-15 |

Run: `python cmp_mp50.py DIR_RC6 DIR_RC8`, with the two zips unzipped into the two folders. `cmp_mp.m` expects
copies of the files renamed `r6_mp_*.m` and `r8_mp_*.m` (with the function name in the first line changed to
match) in the current folder.

The random points use c and sin I from one random I, η and β from one random e, and independent standard normals
for T, Tc and Tcp. That is enough here, because both files of a pair are the same expression in these symbols.
