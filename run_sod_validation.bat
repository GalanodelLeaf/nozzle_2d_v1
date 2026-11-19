@echo off
REM Run the full Sod validation: convergence, scheme comparison, exact-solution cross-check, plots
python scripts\run_sod_validation.py %*
