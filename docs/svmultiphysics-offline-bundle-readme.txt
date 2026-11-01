HEART: pinned svMultiPhysics pipe reproduction bundle (research only)

This bundle contains public synthetic case inputs and a stored upstream
reference from svMultiPhysics commit 100b5ac4ea54e501e7750efb669339c63963fc14.
It does not include a solver image or a Heart/upstream comparison. The input
and reference files are checked against a pinned manifest before execution.
The separate LICENSE-svMultiPhysics.txt applies to upstream material.

On a non-root Linux x86-64 host with Docker access and Python 3 + NumPy:

  bash scripts/run_svmultiphysics_pipe_offline.sh /absolute/path/to/new-output

The output directory must not exist. Docker must be able to pull the pinned
image by digest; the actual solver container has networking disabled. The
run records input verification, image inspection, solver log and exit code.
A successful solver writes case/1-procs/result_005.vtu; comparison.json then
reports reference field differences and the output TimeValue check. Inspect
both the report and solver log. Missing or wrong TimeValue causes the complete
reproduction check to fail even if fields match. The stored reference itself
has no TimeValue. A failed solver or comparison remains a failed result.

The image's exact source revision has not been established. This bundle was
prepared without a live svMultiPhysics run in the originating environment.
A successful run is one numerical regression, not clinical validation, a
patient-specific simulation or a matched comparison against Heart.
