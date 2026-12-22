# Monte Carlo simulation

The Fortran sources and makefile accompany an example input, `Unknot_260_m24.sim`, for a 260-segment unknot with ΔLk = −24.

## Build status

This copy is incomplete. The supplied `monte` target requires GNU Fortran and the following HOMFLY files that are missing from this distribution.

- `cross.c`, `homfly1_21.c`, `polynomesAZ.c`
- `cross.h`, `polynomesAZ.h`, `ScoilHOMFLY.h`

The makefile also copies the executable to `../bin`. Its default target builds additional Python modules, including one requiring `fbp.f90`.

## Example invocation

With a working `monte` executable on the PATH, run the following from the input directory.

```sh
monte Unknot_260_m24.sim -traj Unknot_260_m24.traj -erg Unknot_260_m24.erg -alex -v
```

The input requests 200,000 saved configurations at intervals of 1,000 steps.
