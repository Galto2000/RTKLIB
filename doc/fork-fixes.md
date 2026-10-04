# RTKLIB fork fixes

This fork is based on **RTKLIB v2.4.3-b34**. The `b34-clock-atmos-fixes`
branch includes the convergence correction described below.

## Premature convergence in point positioning

The first point-position iteration is a geometric bootstrap pass. It skips
satellite azimuth/elevation calculation, elevation and signal-strength checks,
and atmospheric model evaluation. When the starting position was already
accurate, its small position/clock update could satisfy the convergence test
on this first pass. Validation then received zero satellite angles and rejected
the solution with zero GDOP (geometric dilution of precision). A failed
preliminary point-position solve could prevent relative positioning and leave
that epoch without a saved position.

The correction in [src/pntpos.c](../src/pntpos.c) makes two changes:

- `rescode()` initializes the ionosphere/troposphere delays (`dion`, `dtrp`)
  and their variances (`vion`, `vtrp`) to zero. The bootstrap pass reads these
  variables before atmospheric models assign them.
- `estpos()` requires `i>0` as well as the existing `norm(dx,NX)<1E-4`
  convergence condition. A full measurement pass must calculate angles,
  apply measurement checks and configured corrections, and produce its own
  small update before convergence can be accepted.

The bootstrap pass, convergence tolerance, iteration limit, and existing
validation limits remain unchanged. Initialization removes undefined reads;
requiring the full pass corrects the premature-validation ordering.

## Commands readers can run

On Linux with GCC and GNU Make, run the following from the repository root.

Build and run the focused regression:

```sh
make -C test/utest CC=gcc check-pntpos
```

This builds `test/utest/t_pntpos`, runs its 19 cases, and writes per-case traces
in `test/utest`. Successful completion prints `PASS all 19 focused cases`.
The target is independent of the legacy `all` and `utest` targets and does
not require LAPACK or BLAS.

Build the corrected console solver from this fork:

```sh
make -C app/consapp/rnx2rtkp/gcc -B -j2 \
  CC=gcc LDLIBS="-lm -lrt -pthread" rnx2rtkp
```

`-B` forces recompilation so existing objects or an older executable cannot
be reused. The result is `app/consapp/rnx2rtkp/gcc/rnx2rtkp`. The library
override uses the makefile's default configuration without `IERS_MODEL`,
avoiding its default link dependency on the optional IERS/Fortran archive.

## Previously completed verification

Verification completed on 2026-10-03 used clean source copies and a separately
built corrected executable:

- All **19 focused cases passed**, covering accurate, unknown, and offset
  starting positions, measurement exclusions, validation rejections, and
  atmospheric corrections/weights. An initialization-only control reproduced
  the zero-angle GDOP rejection, isolating the convergence-ordering defect.
- The saved static base-rover replay recovered **t=17 seconds** and produced
  **61/61 positions: 60 fixed (Q=1) and one Q=5**. Previously saved coordinates,
  quality, satellite counts, and clocks were preserved at saved precision;
  some later reported uncertainty fields changed by 0.0001 m.
- The previous single-point example retained all 61 positions and all thirteen
  saved solution-value fields at saved precision, with unchanged reported
  RMS and maximum position errors.

The separate **t=0 ambiguity-initialization issue remains unresolved**. That
epoch still has Q=5 with zero reported satellites and phase-outlier rejections;
it should not be treated as a clean independent single-point baseline.

These results concern controlled synthetic recordings. They do not establish
general real-world accuracy or correctness of resolved integer ambiguities.
