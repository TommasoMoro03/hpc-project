#!/bin/bash
#SBATCH --job-name=nbody-serial
#SBATCH --account=dssc
#SBATCH --partition=EPYC
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --exclusive
#SBATCH --time=00:10:00
#SBATCH --output=results/serial_timing_%j.out

# Submit from the project root: sbatch jobs/serial_timing.sbatch
set -e

N=10000
STEPS=20
IC=ic_plummer_$N.bin
ARGS="--input $IC --nsteps $STEPS --dt 1e-4 --eps 0.05 --energy-every $STEPS --quiet"

hostname
gcc --version | head -1
make -C baseline clean && make -C baseline CC=gcc
make -C src clean && make -C src CC=gcc
./baseline/generate_ic --model 0 --n $N --seed 42 --output $IC

echo "## same result as the baseline?"
./baseline/nbody_direct_serial $ARGS --output final_baseline.bin &
BASELINE_PID=$!
./src/nbody_serial $ARGS --output final_serial.bin
wait $BASELINE_PID
cmp final_baseline.bin final_serial.bin && echo "final states identical"

echo "## timing: 5 runs"
for r in 1 2 3 4 5; do
    srun -n 1 -c 1 --cpu-bind=cores ./src/nbody_serial $ARGS
done
