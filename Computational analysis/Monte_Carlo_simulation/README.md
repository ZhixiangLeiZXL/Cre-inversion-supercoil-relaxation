# Monte Carlo simulation

This directory contains Fortran source files and an example input file for the Monte Carlo simulations of DNA conformations described in the manuscript.

## Files

| File | Description |
|---|---|
| `monte.f90` | Main Monte Carlo simulation program. |
| `fwlc.f90` | DNA chain model and simulation routines. |
| `forfun.f90` | Supporting numerical and geometric routines. |
| `makefile` | Compilation instructions. |
| `Unknot_260_m24.sim` | Example input for an unknotted DNA chain with 260 segments and ΔLk = −24. |

## Dependencies

Compilation of `monte` requires GNU Fortran and additional HOMFLY source and header files, which are not included in this repository.

## Example usage

With the `monte` executable available on the system PATH, run:

```bash
monte Unknot_260_m24.sim -traj Unknot_260_m24.traj -erg Unknot_260_m24.erg -alex -v
```

The example simulation saves 200,000 configurations at intervals of 1,000 Monte Carlo steps.
