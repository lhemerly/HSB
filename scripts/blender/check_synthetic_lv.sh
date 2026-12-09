#!/usr/bin/env bash
# Demonstrate the Blender correction and reimport on the native analytic test shell.
set -euo pipefail
if [[ $# != 3 ]]; then
  echo 'Usage: check_synthetic_lv.sh BLENDER HEMO_MCP NEW_RUN_DIRECTORY' >&2
  exit 2
fi
blender=$(realpath "$1")
mcp=$(realpath "$2")
dir=$(realpath -m "$3")
scripts=$(dirname "$(realpath "$0")")
mkdir "$dir"
export HEMO_DATA_DIRECTORY="$dir/store"
export HEMO_OWNER_ID=21706a26-0881-4970-b008-38b1c83202e2
run() {
    local script=$1
    shift
    "$blender" --background --factory-startup --disable-autoexec -t 2 --python-exit-code 1 \
        --python "$scripts/$script" -- "$@"
}
run synthetic_lv_repair.py source "$dir"
run heart_handoff.py prepare --source "$dir/original.glb" --provenance "$dir/source.json" --out "$dir/handoff"
run synthetic_lv_repair.py repair "$dir"
run heart_handoff.py reimport --source "$dir/original.glb" --provenance "$dir/source.json" \
    --handoff "$dir/handoff/handoff.json" --review "$dir/review.json" --blend "$dir/edited.blend" \
    --mcp "$mcp" --out "$dir/revision"
run synthetic_lv_repair.py verify "$dir" "$mcp"
