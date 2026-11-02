#!/bin/sh
# Relocatable launcher only; simulation and imaging workflows remain in Rust.
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)
usage() {
    cat <<'EOF'
HEART local research preview
  ./heart dicom-demo NEW_VIEWER.html
  ./heart circulation-demo NEW_DIRECTORY
  ./heart contract-lv NEW_DIRECTORY [experiment options]
  ./heart api [--help]
  ./heart workbench [--help]
  ./heart hemo-api [--help | --version | --print-openapi]
  ./heart hemo-sim [arguments]
  ./heart hemo-viewer [arguments]

contract-lv uses the mixed formulation and corrected published-equation loads.
It requires a separately installed pinned native backend, configured with:
  HEART_3D_BUILD=/path/to/native-build
  HEART_MPI_PREFIX=/path/to/openmpi
  HEART_VTK_PREFIX=/path/to/vtk
See README.txt for platform, accuracy and redistribution limits.
api requires HEMO_API_TOKEN, HEMO_OWNER_ID and HEMO_DATA_DIRECTORY.
workbench is a legacy alias for the same host; visualization is a separate project.
HEMO_EXAM_NATIVE_CONFIG optionally enables the separately installed 3D solver.
HEMO_EXAM_MESH_CONFIG configures the separately installed TetGen mesher.
HEMO_EXAM_RECONSTRUCTION_CONFIG configures the optional CT worker.
HEMO_EXAM_MR_RECONSTRUCTION_CONFIG configures the optional cine MR worker.
HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG configures the optional whole-heart MR worker.
EOF
}
command=${1:---help}
if [ "$#" -gt 0 ]; then shift; fi
case "$command" in
    --help|-h|help) usage ;;
    hemo-sim|hemo-viewer|hemo-api) exec "$root/bin/$command" "$@" ;;
    api|workbench)
        if [ "$#" -eq 1 ] && [ "$1" = --help ]; then
            exec "$root/bin/hemo-api" --help
        fi
        [ "$#" -eq 0 ] || { usage >&2; exit 2; }
        : "${HEMO_API_TOKEN:?Set HEMO_API_TOKEN to the private bearer token}"
        : "${HEMO_OWNER_ID:?Set HEMO_OWNER_ID to the owner UUID}"
        : "${HEMO_DATA_DIRECTORY:?Set HEMO_DATA_DIRECTORY to private storage outside this package}"
        exec "$root/bin/hemo-api"
        ;;
    dicom-demo)
        [ "$#" -eq 1 ] || { usage >&2; exit 2; }
        exec "$root/bin/hemo-viewer" --demo --output "$1"
        ;;
    circulation-demo)
        [ "$#" -eq 1 ] || { usage >&2; exit 2; }
        exec "$root/bin/hemo-sim" demo-suite \
            --solver-0d "$root/bin/svzerodsolver" \
            --solver-1d "$root/bin/OneDSolver" --output "$1"
        ;;
    contract-lv)
        if [ "$#" -eq 1 ] && [ "$1" = --help ]; then
            exec "$root/bin/hemo-sim" contract-lv --help
        fi
        [ "$#" -ge 1 ] || { usage >&2; exit 2; }
        output=$1; shift
        : "${HEART_3D_BUILD:?Set HEART_3D_BUILD to the pinned native build directory}"
        : "${HEART_MPI_PREFIX:?Set HEART_MPI_PREFIX to the native OpenMPI installation}"
        : "${HEART_VTK_PREFIX:?Set HEART_VTK_PREFIX to the native VTK installation}"
        exec "$root/bin/hemo-sim" contract-lv \
            --solver "$HEART_3D_BUILD/build/bin/svmultiphysics" \
            --build-record "$HEART_3D_BUILD/build.json" \
            --case-dir "$root/examples/svmultiphysics-active-lv/mixed-input" \
            --runtime-prefix "$HEART_MPI_PREFIX" \
            --library-dir "$HEART_MPI_PREFIX/lib" \
            --library-dir "$HEART_VTK_PREFIX/lib" \
            --formulation mixed --loading-profile published-ode --output "$output" "$@"
        ;;
    *) usage >&2; exit 2 ;;
esac
