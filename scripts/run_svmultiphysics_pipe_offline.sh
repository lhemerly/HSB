#!/usr/bin/env bash
# Run the pinned public svMultiPhysics case from a verified offline input bundle.
set -euo pipefail
if [[ $# -ne 1 ]]; then
  printf 'Usage: %s NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi
for tool in python3 docker; do
  command -v "$tool" >/dev/null || { printf '%s is required\n' "$tool" >&2; exit 2; }
done
python3 -c 'import numpy' || { printf 'Python 3 NumPy is required\n' >&2; exit 2; }
if [[ $(id -u) -eq 0 ]]; then
  printf 'Run as a non-root user with Docker access; OpenMPI may reject root.\n' >&2
  exit 2
fi
bundle=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
python3 "$bundle/scripts/verify_svmultiphysics_pipe_inputs.py" "$bundle/manifest.json" "$bundle/case"
umask 077
mkdir -- "$1"
output=$(cd -- "$1" && pwd -P)
if [[ $output == *','* || $output == *$'\n'* ]]; then
  printf 'Output path cannot contain a comma or newline for Docker bind mounts.\n' >&2
  exit 2
fi
cp -a -- "$bundle/case" "$output/case"
python3 "$bundle/scripts/verify_svmultiphysics_pipe_inputs.py" "$bundle/manifest.json" "$output/case" > "$output/input-verification.log"
image='simvascular/svmultiphysics@sha256:742942593acf33f6b91f3cd6f6c9db6714ee1e0dd4ae7d0d5b558ff7f3bd811f'
docker pull "$image" > "$output/image-pull.log" 2>&1
docker image inspect "$image" > "$output/image-inspect.json"
if docker run --rm --network none --pull never --user "$(id -u):$(id -g)" -e HOME=/tmp \
    --mount "type=bind,src=$output/case,dst=/case" --workdir /case "$image" \
    timeout --signal=TERM --kill-after=30s 2700s \
    /openmpi/bin/mpirun -np 1 /build-trilinos/svMultiPhysics-build/bin/svmultiphysics solver.xml \
    > "$output/solver.log" 2>&1; then
  printf '0\n' > "$output/solver-exit-code.txt"
else
  code=$?
  printf '%s\n' "$code" > "$output/solver-exit-code.txt"
  printf 'Solver failed or timed out; inspect %s/solver.log\n' "$output" >&2
  exit "$code"
fi
if [[ ! -f "$output/case/1-procs/result_005.vtu" ]]; then
  printf 'Solver exited successfully but result_005.vtu is missing; inspect %s/solver.log.\n' "$output" >&2
  exit 3
fi
if python3 "$bundle/scripts/compare_svmultiphysics_upstream_run.py" \
    "$output/case/result_005.vtu" "$output/case/1-procs/result_005.vtu" "$output/comparison.json"; then
  printf 'Completed; inspect %s/comparison.json and solver.log.\n' "$output"
else
  code=$?
  printf 'Comparison failed or time is unverified; inspect %s/comparison.json and solver.log.\n' "$output" >&2
  exit "$code"
fi
