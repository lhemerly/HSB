# Independent pipe-fluid momentum audit

The existing pipe checks independently reconstruct boundary flux, solid
equilibrium, and interface force transfer. This experiment additionally
integrates the P2 ALE fluid momentum equation and P1 weak divergence from
recorded fields and the converted tetrahedra. It uses the probe's fixed
numerical inputs: density `1`, viscosity `0.04`, timestep `1e-4`, zero body
force, symmetric-gradient viscosity, and start/end pressures `50000` and `0`.
The coupling code uses a quadratic mesh trajectory: at an initial rest state
the endpoint mesh velocity is twice the displacement divided by timestep.
Later coupled steps require recorded initial and endpoint mesh velocities;
the current long-running probe binaries do not record them, so this tool can
audit at most their first step. The Stokes ALE equation includes mesh advection; the
nonlinear equation includes fluid and mesh advection. A trace alone does not
prove the executable used these inputs: bind it to the run's source and input
receipts separately.

The momentum, quadrature, reaction and divergence checks below were set
before observing the fixed-wall result. After that result, the audit was
corrected for quadratic moving-mesh velocity and given the boundary-velocity
check below; the fixed-wall limit matches the earlier boundary audit. No
coupled trace has yet been evaluated with these checks.

* The maximum free-node momentum residual, normalized by the maximum free-node
  sum of absolute assembled contributions, is at most `1e-7`.
* The maximum difference between independently integrated fourth- and
  fifth-order Duffy-Gauss momentum results, divided by the same scale, is at
  most `1e-10`.
* For a coupled trace, the maximum difference from the recorded uncondensed
  reaction, using the same scale, is at most `1e-7`.
* The recorded constrained fluid velocity agrees with the reconstructed
  endpoint mesh velocity within `1e-10` for the fixed-wall case and `1e-7`
  for coupled traces, in the probe's numerical velocity units.
* For the archived fixed-wall trace, the reconstructed maximum weak
  divergence differs from its reported diagnostic by at most `1e-12` in the
  probe's numerical units. For coupled traces, weak divergence is reported
  but is not given a separate physical acceptance threshold here.

On small deterministic fields, compare both Stokes and nonlinear volume
integrals with the existing independent reaction integrator, and test the
constant-traction face integral and mesh-orientation guards. Next apply the
checks to the archived fixed-wall field, retaining failures rather than
changing the gates after observing the result. Later apply the same tool to
completed coupled traces, if available. The boundary tags must cover the
domain and point outward, and an existing output report is never replaced.
This is a discrete equation consistency check, not mesh/time refinement, an
upstream solver comparison, physical-unit provenance or clinical validation.

## Observed fixed-wall result

The archived fixed-wall field passed the momentum audit: the normalized
maximum free residual was `8.79e-11`, the normalized quadrature difference
was `1.25e-15`, and maximum weak divergence was `8.64e-10` in the probe's
numerical units. The [audit report](evidence/svmultiphysics-pipe-momentum-audit.json)
records the input hashes and all metrics; a deliberately altered pressure
field failed the momentum gate. The [receipt](evidence/svmultiphysics-pipe-momentum-result.json)
records source digests and test scope. This result does not establish
accuracy of a moving-wall or nonlinear coupled run.

```sh
OPENBLAS_NUM_THREADS=1 python3 scripts/test_svmultiphysics_pipe_fsi_momentum.py -v
gzip -dc docs/evidence/svmultiphysics-pipe-fluid-probe.json.gz > /tmp/heart-pipe-fluid-field.json
OPENBLAS_NUM_THREADS=1 python3 scripts/audit_svmultiphysics_pipe_fsi_momentum.py \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-pipe-fluid-field.json /tmp/heart-pipe-momentum-audit.json
```
