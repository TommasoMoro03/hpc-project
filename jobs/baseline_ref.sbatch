#!/bin/bash
#SBATCH --job-name=nbody-ref
#SBATCH --account=dssc
#SBATCH --partition=EPYC
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --time=00:30:00
#SBATCH --output=results/baseline_ref_%j.out
set -e

N=10000
STEPS=100
ARGS="--input ic_plummer_$N.bin --nsteps $STEPS --dt 1e-4 --eps 0.05"

echo "## node";  hostname; lscpu | grep -E "Model name|NUMA node\(s\)|L3"
echo "## build"; gcc --version | head -1
make -C baseline clean
make -C baseline CC=gcc

./baseline/generate_ic --model 0 --n $N --seed 42 --output ic_plummer_$N.bin

echo "## energy check (energy every 10 steps)"
srun --cpu-bind=cores ./baseline/nbody_direct_serial $ARGS --energy-every 10

echo "## timing: 5 runs, energy only at start and end"
TIMEFORMAT="run %R s"
for r in 1 2 3 4 5; do
    time srun --cpu-bind=cores ./baseline/nbody_direct_serial $ARGS --energy-every $STEPS --quiet
done
