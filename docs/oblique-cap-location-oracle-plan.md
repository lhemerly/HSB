# Manufactured cap-location diagnostic: fixed protocol

The frozen experimental diagonal benchmark still fails its velocity gate. Test
a narrow hypothesis: imposing cap pressure at a ghost-node center displaced
from the physical cap contributes to the observed error. This is an
oracle-assisted diagnostic, not a proposed clinical or general boundary
condition: use the known analytical pressure gradient -100 Pa/m to prescribe
p(s)=100*(L/2-s) at each ghost center. The values are the exact linear
continuation of the manufactured pressure profile; they are unavailable in a
general unknown flow. This study cannot justify fitting, adopting, or applying
that gradient to the anatomical case.

Reuse the exact synthetic diagonal fixture, masks, node-to-interior choices,
initial state, grids, physical parameters and CPU/Vulkan backends from the
frozen diagonal experiment. Assign a separate internal pressure-port ID to
each ghost node so the existing solver can receive its oracle value without
changing the solver. Aggregate the per-node mass transfers back to the two
physical cap IDs for reporting. Record both the original cap-labeled and unique
node maps and all node targets. Source-cap identity remains unchanged. The
original input and topology arrays must match the diagonal baseline, and the
selected analytical linear pressure evaluated at each link/cap intersection
must equal its corresponding prescribed cap value within 1e-12 Pa.

Compare the same analytical velocity, pressure, two cap-flow and transverse
metrics on N=8,16,32, and apply all previously declared physics/refinement,
Mach, mass and CPU/Vulkan parity gates unchanged. Report the difference from the
frozen uniform-node-pressure baseline; no new post-hoc tolerance will determine
a pass. Independently reconstruct the unique-port mapping, ghost pressures,
initial state, first f64 step, grouped second-step transfer/collision ledger,
final fields, per-cap final flows and physical-reference gates. Exact run,
input, source and baseline-audit hashes, failed cases and limits are retained.

This changes prescribed node pressures while preserving physical cap values in
the exact reference interpolation. It does not reproduce a realistic unknown
pressure gradient, prove general accuracy, or make the original failed gate
pass retroactively. Use the same process, VRAM and output limits as the frozen
plan; no anatomical pressure simulation or source mapper change.
