#!/usr/bin/env bash
# Reproduce one pinned upstream 3D FSI regression on a Docker-capable host.
set -euo pipefail

if [[ $# -ne 1 ]]; then
  printf 'Usage: %s NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi
if ! command -v docker >/dev/null || ! command -v python3 >/dev/null; then
  printf 'Docker and Python 3 with NumPy are required.\n' >&2
  exit 2
fi
python3 -c 'import numpy' || { printf 'Python 3 NumPy is required.\n' >&2; exit 2; }

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
mkdir -- "$1"
output_dir=$(cd -- "$1" && pwd -P)
image='simvascular/svmultiphysics@sha256:742942593acf33f6b91f3cd6f6c9db6714ee1e0dd4ae7d0d5b558ff7f3bd811f'

# The fetcher verifies every public input and refuses existing destinations.
python3 "$script_dir/fetch_svmultiphysics_pipe.py" "$output_dir/case" > "$output_dir/fetch.log" 2>&1
docker pull "$image" > "$output_dir/image-pull.log" 2>&1
docker image inspect "$image" > "$output_dir/image-inspect.json"

# Inputs are the synthetic public case only. No network is needed by the solve.
# Run as the invoking UID so output files can be removed by their owner.
if docker run --rm --network none --user "$(id -u):$(id -g)" -e HOME=/tmp \
    --mount "type=bind,src=$output_dir/case,dst=/case" --workdir /case "$image" \
    timeout --signal=TERM --kill-after=30s 2700s \
    /openmpi/bin/mpirun -np 1 /build-trilinos/svMultiPhysics-build/bin/svmultiphysics solver.xml \
    > "$output_dir/solver.log" 2>&1; then
  printf '0\n' > "$output_dir/solver-exit-code.txt"
else
  code=$?
  printf '%s\n' "$code" > "$output_dir/solver-exit-code.txt"
  printf 'Solver failed or timed out; inspect %s/solver.log\n' "$output_dir" >&2
  exit "$code"
fi

if python3 "$script_dir/compare_svmultiphysics_upstream_run.py" \
    "$output_dir/case/result_005.vtu" "$output_dir/case/1-procs/result_005.vtu" \
    "$output_dir/comparison.json"; then
  :
else
  code=$?
  printf 'Comparison failed or output time is unverified; inspect %s/comparison.json and solver.log.\n' "$output_dir" >&2
  exit "$code"
fi
printf 'Completed; inspect %s/comparison.json and solver.log.\n' "$output_dir"
