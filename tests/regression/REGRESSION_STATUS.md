# Regression status — current record

**Gates 1-5 and 8 pass; 6 and 7 fail on a pre-existing drift (below), not on
the last physics change.** This is the live record of the test suite: what was
run, on what, and what came out. Regenerate it whenever the
baselines are regenerated, so it never disagrees with `baselines/`.

| | |
|---|---|
| **Commit** | parent of the commit that last touched this file (`git log -- tests/regression/REGRESSION_STATUS.md`) |
| **Branch** | `refactor` |
| **Captured** | 2026-12-18 (baselines regenerated for the MT_CKD H₂O continuum density fix; see `CHANGES.md` §3) |
| **Compiler** | GNU Fortran (Homebrew GCC 16.2.0) 16.2.0 |
| **NetCDF Fortran** | 4.6.4 |
| **Platform** | macOS 27.2.1, arm64 |
| **Python** | 3.14.10 venv with `numpy`, `netCDF4`, `cffi` |
| **Line list** | HITRAN-2024 for H₂O/CO₂/CH₄/C₂H₆/NH₃/CO; O₂/O₃ HITRAN-2020. HITRAN-2016 via `--exort h16` |
| **Haze optics** | `data/aerosol/haze_n84_b40_mie.nc` |

How the baselines got here (n68equiv → exort, HITRAN-2016 → 2024, the H₂O
temperature-index fix, the MT_CKD continuum density fix) is summarised in
`CHANGES.md`.

**Known red: gates 6 and 7.** `94b5628` (orbit day from ExoCAM
`get_curr_orbit_day`) edited `3dmodels/src.cam.exort/exo_radiation_cam_intr.F90`
only, not `source/src.main/`. So `check --exort` reports that one file drifted,
and `regenerate --exort` would silently revert `94b5628`: do not run it until
the change is ported to `source/`. The CAM compile gate then fails on the
bundle as committed, because its stub `time_manager` has no
`get_curr_orbit_day`. Every other shared file, `calc_opd_mod.F90` included,
is byte-identical to `source/`, and the bundle compiled in all five macro
combinations with the pre-`94b5628` `exo_radiation_cam_intr.F90`.

---

## 1. Regression suite — 32/32, Δ = 0

```
cd tests/regression && python run_regression.py
```

```
=== regression results: exort.exe (h24) (rtol=0.001, atol=0.001) ===
  case                                 LWUP_TOM [W/m2]                     SWDN_SFC [W/m2]                   
  TS250K_G2V                 PASS        177.508 vs   177.508 (Δ  +0.000)    292.828 vs   292.828 (Δ  +0.000)
  TS250K_BB3400              PASS        177.508 vs   177.508 (Δ  +0.000)    278.875 vs   278.875 (Δ  +0.000)
  TS273K_G2V                 PASS        223.126 vs   223.126 (Δ  +0.000)    271.280 vs   271.280 (Δ  +0.000)
  TS273K_BB3400              PASS        223.126 vs   223.126 (Δ  +0.000)    239.519 vs   239.519 (Δ  +0.000)
  TS300K_G2V                 PASS        263.159 vs   263.159 (Δ  +0.000)    232.487 vs   232.487 (Δ  +0.000)
  TS300K_BB3400              PASS        263.159 vs   263.159 (Δ  +0.000)    178.468 vs   178.468 (Δ  +0.000)
  TS320K_G2V                 PASS        277.624 vs   277.624 (Δ  +0.000)    197.633 vs   197.633 (Δ  +0.000)
  TS320K_BB3400              PASS        277.624 vs   277.624 (Δ  +0.000)    130.941 vs   130.941 (Δ  +0.000)
  TS340K_G2V                 PASS        287.705 vs   287.705 (Δ  +0.000)    162.426 vs   162.426 (Δ  +0.000)
  TS340K_BB3400              PASS        287.705 vs   287.705 (Δ  +0.000)     91.678 vs    91.678 (Δ  +0.000)
  TS360K_G2V                 PASS        288.379 vs   288.379 (Δ  +0.000)    127.303 vs   127.303 (Δ  +0.000)
  TS360K_BB3400              PASS        288.379 vs   288.379 (Δ  +0.000)     61.569 vs    61.569 (Δ  +0.000)
  2barCO2_dry_Mars_G2V       PASS         92.937 vs    92.937 (Δ  +0.000)    138.011 vs   138.011 (Δ  +0.000)
  2barCO2_co2cloud_Mars_G2V  PASS         33.955 vs    33.955 (Δ  +0.000)     71.891 vs    71.891 (Δ  +0.000)
  TS300K_haze_G2V            PASS        261.924 vs   261.924 (Δ  +0.000)    194.116 vs   194.116 (Δ  +0.000)
  TS300K_hazethick_G2V       PASS        243.715 vs   243.715 (Δ  +0.000)     63.387 vs    63.387 (Δ  +0.000)
  CH4_realistic_G2V          PASS        308.390 vs   308.390 (Δ  +0.000)    313.875 vs   313.875 (Δ  +0.000)
  CH4_realistic_BB3400       PASS        308.390 vs   308.390 (Δ  +0.000)    328.411 vs   328.411 (Δ  +0.000)
  CH4_elevated_G2V           PASS        280.718 vs   280.718 (Δ  +0.000)    244.325 vs   244.325 (Δ  +0.000)
  CH4_elevated_BB3400        PASS        280.718 vs   280.718 (Δ  +0.000)    190.439 vs   190.439 (Δ  +0.000)
  CO_realistic_G2V           PASS        311.769 vs   311.769 (Δ  +0.000)    315.046 vs   315.046 (Δ  +0.000)
  CO_realistic_BB3400        PASS        311.769 vs   311.769 (Δ  +0.000)    331.995 vs   331.995 (Δ  +0.000)
  CO_elevated_G2V            PASS        310.694 vs   310.694 (Δ  +0.000)    312.183 vs   312.183 (Δ  +0.000)
  CO_elevated_BB3400         PASS        310.694 vs   310.694 (Δ  +0.000)    323.603 vs   323.603 (Δ  +0.000)
  NH3_realistic_G2V          PASS        311.707 vs   311.707 (Δ  +0.000)    315.081 vs   315.081 (Δ  +0.000)
  NH3_realistic_BB3400       PASS        311.707 vs   311.707 (Δ  +0.000)    332.149 vs   332.149 (Δ  +0.000)
  NH3_elevated_G2V           PASS        220.547 vs   220.547 (Δ  +0.000)    291.237 vs   291.237 (Δ  +0.000)
  NH3_elevated_BB3400        PASS        220.547 vs   220.547 (Δ  +0.000)    275.524 vs   275.524 (Δ  +0.000)
  C2H6_realistic_G2V         PASS        311.808 vs   311.808 (Δ  +0.000)    315.080 vs   315.080 (Δ  +0.000)
  C2H6_realistic_BB3400      PASS        311.808 vs   311.808 (Δ  +0.000)    332.144 vs   332.144 (Δ  +0.000)
  C2H6_elevated_G2V          PASS        270.616 vs   270.616 (Δ  +0.000)    313.419 vs   313.419 (Δ  +0.000)
  C2H6_elevated_BB3400       PASS        270.616 vs   270.616 (Δ  +0.000)    325.279 vs   325.279 (Δ  +0.000)

32/32 cases passed.
```

- 12 clear TS × {G2V, blackbody_3400K};
- clear Mars and CO₂-ice-cloud Mars;
- two haze loadings (thin τ≈0.5, thick τ≈8.6);
- 16 minor-gas cases: CH₄/CO/NH₃/C₂H₆ × {realistic, elevated} × 2 stars, single gas in N₂.

All `pver=300`.

## 2. Multi-column — batch ≡ singles, threaded ≡ serial

```
cd tests/regression && python multicol_check.py
```

```
== batch vs singles (exact, max |delta| must be 0) ==
  col 0 (TS250K_G2V): max|d|=0.000e+00  PASS
  col 1 (TS300K_G2V): max|d|=0.000e+00  PASS
  col 2 (TS340K_G2V): max|d|=0.000e+00  PASS

== batch OMP_NUM_THREADS=8 vs 1 (exact) ==
  threaded vs serial: max|d|=0.000e+00  PASS
PASS
```

## 3. Per-column gravity / insolation

```
cd tests/regression && python percol_config_check.py
```

```
== batch (per-column config) vs singles (namelist config) ==
  col 0 (default): max|d|=0.000e+00  PASS
  col 1 (marsG): max|d|=0.000e+00  PASS
  col 2 (marsGscon): max rel=0.000e+00  PASS
PASS
```

Per-column gravity is exact; per-column stellar constant differs only by
floating-point rounding order (gate: 1e-10).

## 4. Library API — Python binding

```
python tools/exort_pytools/verify_lib.py
```

```
=== TS300K_G2V: library vs baseline (rtol=1e-05, atol=0.0001) ===
  LWUP            PASS  max|d|=1.523e-05  max rel=5.724e-08
  LWDN            PASS  max|d|=1.484e-05  max rel=5.612e-08
  SWUP            PASS  max|d|=3.752e-06  max rel=5.644e-08
  SWDN            PASS  max|d|=1.523e-05  max rel=5.321e-08
  LWHR            PASS  max|d|=1.188e-07  max rel=5.382e-08
  SWHR            PASS  max|d|=5.747e-08  max rel=5.539e-08
  FSDTOA          PASS  max|d|=1.025e-05  max rel=3.015e-08
  LWUP_SPECTRAL   PASS  max|d|=1.802e-06  max rel=5.915e-08
  LWDN_SPECTRAL   PASS  max|d|=1.871e-06  max rel=5.876e-08
  SWUP_SPECTRAL   PASS  max|d|=4.763e-07  max rel=5.852e-08
  SWDN_SPECTRAL   PASS  max|d|=1.900e-06  max rel=5.950e-08

=== determinism (exact, max |delta| must be 0) ===
  repeat run_column    PASS  max|d|=0.000e+00
  run_columns[0]       PASS  max|d|=0.000e+00
  run_columns[1]       PASS  max|d|=0.000e+00

LWUP_TOM=263.159 W/m2   SWDN_SFC=232.487 W/m2
PASS
```

Residuals vs the committed baselines are ~6e-8 relative — the float32 storage
precision of the baseline files, not a solver difference.

## 5. Library API — C harness

```
cd tests/lib && make run
```

```
=== library vs baseline ../regression/baselines/RTprofile_out_TS300K_G2V.nc (rtol=1e-05, atol=0.0001) ===
  LWDN                     PASS  max|d|=1.484e-05
  LWUP                     PASS  max|d|=1.523e-05
  SWDN                     PASS  max|d|=1.523e-05
  SWUP                     PASS  max|d|=3.752e-06
  LWHR                     PASS  max|d|=1.188e-07
  SWHR                     PASS  max|d|=5.747e-08
  FSDTOA                   PASS  max|d|=1.025e-05
  LWDN_SPECTRAL            PASS  max|d|=1.871e-06
  LWUP_SPECTRAL            PASS  max|d|=1.802e-06
  SWDN_SPECTRAL            PASS  max|d|=1.900e-06
  SWUP_SPECTRAL            PASS  max|d|=4.763e-07

=== batch determinism (exact) ===
  run_columns[0]           PASS  max|d|=0.000e+00
  run_columns[1]           PASS  max|d|=0.000e+00

LWUP_TOM=263.159 W/m2  SWDN_SFC=232.487 W/m2
PASS
```

## 6. 3-D bundle sync

```
python tools/populate3Dmodels.py check --exort
```

```
<<< exort  (3dmodels/src.cam.exort) >>>
  DRIFT           exo_radiation_cam_intr.F90
============================================================
FAIL: 1 file(s) drifted or missing. Run 'regenerate' to resync (after confirming the source side is the intended truth).
```

**FAIL, pre-existing** (see "Known red" above): the bundle copy carries
`94b5628`, `source/` does not. Do not `regenerate` until it is ported. Every
other shared file is byte-identical to `source/`. The pre-v2 bundles
intentionally diverge and are not checked.

## 7. CAM compile gate

```
bash tests/cam_compile_check/run_all.sh
```

```
Error: Symbol 'get_curr_orbit_day' referenced at (1) not found in module 'time_manager'
Error: Function 'get_curr_orbit_day' at (1) has no IMPLICIT type
```

**FAIL, pre-existing**: the stub `time_manager` has no `get_curr_orbit_day`
(`94b5628`, which needs ExoCAM co2-condense). With the pre-`94b5628`
`exo_radiation_cam_intr.F90` the bundle, including the MT_CKD continuum fix,
compiles in all five combinations (no flags; `-DEXORT_CO2CLD`;
`-DEXORT_CARMA`; `-DEXORT_SRF_EMISS`; all three): ALL OK, 2026-12-18.

Compiles the bundle against stubbed CESM modules in all macro combinations.
**This is a compile gate only** — `src.cam.exort` has never had a real ExoCAM
build or run.

## 8. Python loader matches the Fortran reader

```
python tools/exort_pytools/check_load_rtprofile.py
```

```
required : io_1D.F90 15, load_rtprofile 15
optional : io_1D.F90 21, load_rtprofile 21
PASS
```

Static comparison of the `req_*`/`opt_*` reads in `io_1D.F90` with
`load_rtprofile`'s lists (added in PR #6); needs no build.

---

## Reproducing this

```bash
cd build && USER_FC=gfortran make exort     # gfortran needed on arm64
cd ../tests/regression && python run_regression.py
```

If the link fails with `ld: library not found for -lnetcdf`, your
`nf-config --flibs` names the C library without giving its directory:

```bash
env LIBRARY_PATH=$(nc-config --libdir) USER_FC=gfortran make exort
```

If it fails with `ld: library 'System' not found` (seen after a Homebrew
GCC upgrade), point the linker at the macOS SDK:

```bash
env SDKROOT=$(xcrun --show-sdk-path) LIBRARY_PATH=$(nc-config --libdir) USER_FC=gfortran make exort
```

`exort.exe` finds its data through the compiled `exort_rootdir` in
`source/src.main/sys_rootdir.F90`; it must match this checkout's path.

## Keeping this file honest

Regenerate it in the **same commit** that regenerates baselines. A physics
change that moves numbers should update the transcripts here alongside
`baselines/*.nc`, so the two can never disagree.

If you change code and the suite still shows 32/32 Δ=0, the change is
bit-for-bit neutral. If it moves numbers, that is either a bug or an intended
physics change — and an intended one gets its baselines regenerated in the same
commit, called out explicitly in the message. See `REFACTOR_PLAN.md`.
