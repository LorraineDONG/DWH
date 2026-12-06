# DWH — GCADJ 13-param per-cell joint inversion

P-C two-kernel adjoint inversion: P kernel (full-chem + TROPOMI NO2/SO2/CO),
C kernel (CO2 + ML_CO2EN), 13 parameters (4 activity rates + 9 emission factors)
at per-cell (144x91) resolution, coupled via shared activity rates.

## Layout
- `kernel_P/code` — P kernel source (adjoint, incl. sector_emis_mod + TROPOMI CO/SO2)
- `kernel_C/code` — C kernel source
- `kernel_P/runs`, `kernel_C/runs` — run config (input.geos / input.gcadj / run / gc_slurm / chemga.dat ...)
- `driver.py` — outer L-BFGS joint driver
- `obs_operator_check.py` / `percell_check.py` / `gradcheck.py` — gradient validation
- `setup_*.sh` / `patch_*.py` — reproduction scripts

## Inputs you must provide (not in repo)
- `restart.2x25.geos5.YYYYMMDDhh` (restart file)
- `runs/data/` observation data (TROPOMI CO/SO2, POMINO NO2, ML_XCO2EN, SECTOR sector_fracs)
- emission inventories (MEIC/MIX) if needed

## Build
In each kernel: `cd code && make geos` (requires the GEOS-Chem toolchain + netcdf).

## Run
- Joint inversion: `python3 driver.py --maxiter N`
- Gradient checks: `python3 obs_operator_check.py` / `percell_check.py` / `gradcheck.py`
