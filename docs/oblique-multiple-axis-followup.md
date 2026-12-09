# Multiple-axis pressure-node follow-up

This [fixed follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/oblique-multiple-axis-followup-plan.md) tested a single
experimental change on the previously failed synthetic oblique pressure
channel: admit a ghost node touched by multiple axis-adjacent interior cells
when all incident links have the same unambiguous port label, and choose the
neighbor most aligned with the known cap normal. Wall/port conflicts, corner
ties and nodes with no axis neighbor remain rejected. The change exists only
in the experimental fixture; the production mapper is unchanged.

**The candidate failed both its original physical-accuracy gates and its
predeclared improvement gate.** The CPU results against the same analytical
reference were:

| N | Strict-policy velocity error | Candidate velocity error | Strict worst port-flow error | Candidate worst port-flow error | Candidate nodes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 74.21% | 36.01% | 74.48% | 39.85% | 56 |
| 16 | 92.01% | 46.21% | 92.07% | 47.67% | 112 |
| 32 | 97.67% | 64.26% | 97.91% | 65.01% | 232 |

The finest-grid candidate pressure error was 82.90%. Velocity and pressure
refinement trends also failed, while transverse velocity and the storage-aware
mass/Mach checks passed. The candidate improved the observed result, but at
N=32 neither velocity nor worst port-flow error fell below half of the strict
policy's error, as required by the fixed comparison. No-axis candidates remain
solid; their number was 120 at N=32. Additional adjacent pressure nodes can
also interact through the lattice. These observations do not isolate the root
cause or demonstrate a physically correct oblique boundary.

On all aligned cases the initial, one-step, second-step and final arrays, masks,
nodes and pull maps reproduced the frozen baseline bit for bit on the same
backend. The independent audit rebuilt the original geometry, every candidate,
neighbor choice and pull source, initial state, first f64 step, second-step
ledger and final fields. CPU–Vulkan parity gates passed, as did the aligned
physics controls, but agreement between implementations does not repair the
oblique failure. The test uses the previously observed geometry and joint
space/time refinement, so it is not independent validation.

The twelve runs took 28.58 s; the independent audit took 3.33 s and about
672 MiB peak RSS. The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-multiple-axis-followup-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-multiple-axis-followup-audit.json) and
[per-step reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-multiple-axis-followup-reports.json)
retain measurements, gate outcomes and hashes. The larger arrays, binary,
source snapshots and logs remain local. No anatomical pressure simulation was
run; the mapped coronary domain remains ineligible. Further work must address
the missing diagonal-only candidates and validate the boundary formulation
against an independent oblique reference rather than adopting this result.
