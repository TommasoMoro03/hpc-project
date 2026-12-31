#!/bin/bash
#SBATCH --job-name=nbody-flags
#SBATCH --account=dssc
#SBATCH --partition=EPYC
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --time=00:10:00
#SBATCH --output=results/flags_%j.out

set -e

FLAGS=${1:?usage: sbatch jobs/flags.sbatch \"FLAGS\"}
N=10000
STEPS=20
ARGS="--input ic.bin --nsteps $STEPS --dt 1e-4 --eps 0.05 --energy-every $STEPS --quiet"

# Private build directory, so that jobs with different flags can run together.
BUILD=$(mktemp -d)
trap 'rm -rf "$BUILD"' EXIT
cp -r src baseline "$BUILD"
cd "$BUILD"

echo "## flags: $FLAGS"
hostname
gcc --version | head -1
gcc $FLAGS -Q --help=target | grep -E '^ +-march='

make -s -C baseline clean all CC=gcc
make -C src clean
make -C src CC=gcc CFLAGS="$FLAGS -Wall -Wextra -Wpedantic -fopt-info-vec-all=vec.txt"
./baseline/generate_ic --model 0 --n $N --seed 42 --output ic.bin

# does vectorization actually work?
echo "## vectorised loops (whole file)"
grep "optimized:" src/vec.txt | sort -u || echo "none"

FIRST=$(grep -n "^static void compute_accelerations_naive" src/nbody_serial.c | cut -d: -f1)
LAST=$(awk -v f="$FIRST" 'NR > f && /^}/ { print NR; exit }' src/nbody_serial.c)
echo "## force kernel (lines $FIRST-$LAST): why loops were not vectorised"
awk -F: -v f="$FIRST" -v l="$LAST" '$2 >= f && $2 <= l && /missed:/' src/vec.txt | sort -u | head -40

# scalar vs vector instructions in the binary
echo "## divisions and square roots in the binary (pd = vector, sd = scalar)"
objdump -d src/nbody_serial | grep -oE "\bv?(div|sqrt)[ps]d\b" | sort | uniq -c

echo "## final state against the baseline (N=2000)"
CHECK="--input ic_check.bin --nsteps $STEPS --dt 1e-4 --eps 0.05 --energy-every $STEPS --quiet"
./baseline/generate_ic --model 0 --n 2000 --seed 42 --output ic_check.bin
./baseline/nbody_direct_serial $CHECK --output final_baseline.bin
./src/nbody_serial $CHECK --output final_src.bin
cmp final_baseline.bin final_src.bin && echo "identical" || echo "different"

echo "## timing: 5 runs"
for r in 1 2 3 4 5; do
    srun --cpu-bind=cores ./src/nbody_serial $ARGS
done
