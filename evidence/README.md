# evidence: records of runs behind statements of the documentation

These folders hold runs that support a statement of the documentation but belong to no test or check. Each folder
has its own README with what was run, on what, and what it shows. They are records, not success conditions:
the release is verified by the steps of `../VALIDATION.md`.

| Folder | Supports |
|---|---|
| `maple_sessions/` | `BrouwerLyddane/maple/README_maple.md`: two Maple sessions give the same mathematics in their `mp_*.m`, not the same bytes |
| `osc2mean_stress/` | the status rule of `bl_osc2mean` (README "Errors and warnings", the help of `bl_osc2mean`) on 5256 states, each with two option sets |
| `tide_effect/` | the one-day position differences between the tide-free and the zero-tide J2 (README, the help of `bl_options`) |
| `line_endings/` | `run_all.py` and check 1B's `make_vectors_1b.py` reproduce every file under Windows line endings (CHANGELOG, rc7) |
