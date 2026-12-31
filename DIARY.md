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

## 3: Compiler flags
- In the setup nothing changes, N=10000, 20 steps, all on the same node (epyc004). One job per flag set.
- **Run:** `sbatch jobs/flags.sbatch "FLAGS"`

| Flags | Force time (median of 5) | ns per pair | Force loop vectorised |
|---|---|---|---|
| `-O2` | 10.762 ± 0.001 s | 5.38 | no |
| `-O3` | 10.761 ± 0.002 s | 5.38 | no |
| `-O3 -march=native` (znver2) | 10.763 ± 0.001 s | 5.38 | no |

- **Result (in short):** flags alone don't help. Note that gcc reports `unsupported control flow in loop`, and that's because of `if (j != i)`.
- Considerations: `-std=c11` turns FMA off in gcc, even with `-march=native`; it needs `-ffp-contract=fast`.
- Compile-only check: removing the `if`, or adding `-ffast-math`, gets the force loop vectorised (4 doubles), so for sure we will time that
- Output: `results/flags_2281643.out`, `flags_2281644.out`, `flags_2281645.out`

## 4: Remove `if (j != i)` from the force loop
- The self term is zero as long as eps > 0, so the program now rejects eps = 0.
- **Run:** `sbatch jobs/flags.sbatch "-O3 -march=native"`, same setup and node (epyc004) as the flags test.
- **Result:** force 10.763 s -> **2.711 ± 0.002 s**, 5.38 -> **1.36 ns per pair**, **3.97x faster**.
- gcc now vectorises the outer loop: 4 particles i at a time (AVX2, 4 doubles), so close to the ideal 4x.
- Check: final state identical to the baseline (N=2000), same energy drift (N=10000).
- Output: `results/flags_2281674.out`
