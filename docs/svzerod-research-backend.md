# Local svZeroDSolver research backend

`scripts/svzerod_research_backend.py` exposes a reusable local Python function
and command-line runner for a caller-supplied svZeroDSolver JSON circuit. It
executes the pinned Linux CPython 3.14 v3.2 module in a separate process,
without rewriting the input. This is an experimental standalone backend; it
is not wired into the Heart REST, MCP, twin, 0D/1D or 3D coupling paths.

The caller must set variable-based output, output all cycles at every step,
and disable adaptive cycle count, coupled mode and derivative output. The
adapter checks the fixed cycle and sample limits, JSON structure and finite
numbers, exact module hash, and a caller-provided provenance label and unit
declaration (`SI` or `unverified`). It retains the exact input, solver log,
CSV and a machine-readable execution receipt in a new directory. The unit
label is an assertion by the caller: the adapter neither converts nor
validates units. Output admission checks field count, finite values, complete
equal time grids, monotonic time and zero initial time. It does not check the
grid against the intended physical period, equations, convergence, or whether
the result is physiologically meaningful.

On Linux the solver process has 90 CPU seconds, 120 wall seconds, a 3 GiB
address-space limit, a 128 MiB per-file limit, limited file descriptors and
disabled core dumps. These are execution bounds, not a security sandbox:
native code runs with the caller's privileges and filesystem/network access.
Use only trusted modules and cases. Limits can produce an explicit failed
receipt and leave partial output; existing directories are never overwritten.
Local input and logs may contain sensitive information, and this interface
does not implement the project's session retention or access-control policy.
It must not be treated as an approved path for identifiable patient data.

```sh
python3 scripts/test_svzerod_research_backend.py
python3 scripts/svzerod_research_backend.py /path/to/case.json /path/to/svzerod.cpython-314-x86_64-linux-gnu.so /tmp/heart-svzerod-backend-run --units unverified --provenance 'synthetic source and case identifier'
```

The module is the previously inspected distributed wheel, not a reproducible
source build. Its BSD-3-Clause license is provided by the upstream distribution;
redistribution must retain its required notices. An adapter execution does not
itself establish external agreement, patient-specific calibration, clinical
validity, or safe medical use. Research integration with explicitly tested unit
conversion, model/measurement provenance, uncertainty, lifecycle, security,
and coupled exchange remains open.

## Observed synthetic checks

The adapter ran the pinned published R–RCR case, changing only the output
layout to variable-based. Its four published flow and pressure traces matched
the stored reference within `5.10e-11` in source numerical units; the largest
time difference was `1.78e-15`. It also ran the published four-chamber case
with full-cycle output enabled: its 48-field, 30-cycle CSV matched the earlier
retained external trajectory byte for byte. A deliberately invalid model
returned a failed execution receipt. These are external-solver regression and
adapter checks, not new Heart-versus-external or clinical comparisons.

The [check record](evidence/svzerod-research-backend.json) pins the adapter,
audit, inputs and outputs. To repeat the complete checks using the pinned
source, module, and retained [30-cycle data](svzerod-four-chamber-30-cycle-plan.md),
choose a new output directory:

```sh
python3 scripts/check_svzerod_research_backend.py /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/svzerod.cpython-314-x86_64-linux-gnu.so /path/to/four-chamber-30-cycle-v1 /tmp/heart-svzerod-backend-check
```

The local check outputs, including the deliberate failure, are retained under
`validation/svzerod-research-backend-check-v1` outside the checkout. The
original published-grid Heart endpoint comparison remains failed. The adapter
demonstrates that calling the mature solver can provide broader standalone 0D
model coverage, but it has not yet demonstrated a safe or accurate integrated
multiscale system.
