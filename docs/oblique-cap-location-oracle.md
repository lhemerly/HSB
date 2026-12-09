# Manufactured pressure at ghost-node centers

This [fixed diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/oblique-cap-location-oracle-plan.md) asks whether the
position of the prescribed pressure explains the remaining failure in the
synthetic [diagonal-node channel](oblique-diagonal-node.md). It uses the
analytical pressure gradient to continue the known linear reference pressure
from each physical cap to each exterior ghost center. Separate internal port
IDs supply those node values to the existing solver; reported mass transfers are
regrouped by the two physical caps. **The analytical gradient is an oracle:**
it is not known in a general flow and this is not an anatomical or clinical
boundary condition.

The frozen masks, original cap labels, node/interior pairs, pull topology and
initial populations were identical. The audit verified the per-node targets and
that their linear interpolation with the reference interior pressure reaches
the intended physical cap pressures. At N=32, CPU results were:

| Metric | Uniform cap value at ghost nodes | Oracle ghost-center pressure |
| --- | ---: | ---: |
| Velocity L2 error | 6.67% | 6.18% |
| Pressure L2 error | 9.07% | 8.65% |
| Worst cap-flow error | 7.16% | 6.61% |

The aligned controls passed their original gates and improved under the oracle.
For the oblique channel, the original fine-grid pressure and flow gates passed,
but **velocity remained above the 5% limit and its refinement trend failed**
on both CPU and Vulkan. The correction modestly improved the fine-grid velocity
error; it did not account for the bulk of the remaining error. At the coarsest
oblique grid the pressure error increased, illustrating that the effect is not
uniform across the tested resolutions. These are already-observed grids with
joint space/time refinement, not an independent holdout.

The independent audit reconstructed the unique-port maps, ghost targets,
first f64 step, grouped second-step mass transfers, collision, final fields and
reference metrics. CPU–Vulkan parity, mass and Mach gates passed. The twelve
processes took 28.73 s in total; the audit took 3.37 s and about 672 MiB peak
RSS. The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-cap-location-oracle-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-cap-location-oracle-audit.json), and
[reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-cap-location-oracle-reports.json) retain results
and hashes. Raw arrays, source snapshots, executable and logs remain local.

Neither the frozen failure nor anatomical eligibility has changed. A general
boundary method still needs a defensible way to impose physical cap pressure
without access to the exact gradient, together with independent oblique
geometry and convergence validation.
