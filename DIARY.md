# Project diary

This document just serves to keep track of what I did for this project

## 1: Baseline reference run
- Imported the professors' code in `baseline/`, only fixed a misplaced comment end.
- **Run:** `jobs/baseline_ref.sbatch`: 1 core, Plummer N=10000, 100 steps, dt=1e-4, eps=0.05, double, `-O2`.
- **Result:** 54.64 ± 0.06 s for the whole program (median of 5), max energy drift 8.1e-8 (limit 1e-3).
- Output: `results/baseline_ref_2263250.out`

## 2: Timers in the serial code
- `src/nbody_serial.c` = baseline + timers, physics unchanged (final state identical to the baseline).
- **Run:** `jobs/serial_timing.sbatch`: same setup, 20 steps.
- **Result:** force 10.817 ± 0.012 s (median of 5), 98.1% of the loop, **5.41 ns per pair**. Drift/kick negligible.
- Takeaway: only the force loop is worth optimising.
- Output: `results/serial_timing_2263615.out`
