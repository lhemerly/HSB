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
  ./heart hemo-sim [arguments]
  ./heart hemo-viewer [arguments]

contract-lv uses the mixed formulation and corrected published-equation loads.
It requires a separately installed pinned native backend, configured with:
  HEART_3D_BUILD=/path/to/native-build
  HEART_MPI_PREFIX=/path/to/openmpi
  HEART_VTK_PREFIX=/path/to/vtk
See README.txt for platform, accuracy and redistribution limits.
EOF
}
command=${1:---help}
if [ "$#" -gt 0 ]; then shift; fi
case "$command" in
    --help|-h|help) usage ;;
    hemo-sim|hemo-viewer) exec "$root/bin/$command" "$@" ;;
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
