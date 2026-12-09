# Collision correction on the observed 3D Beltrami cases

The opt-in voxel collision correction **does not resolve the pressure-refinement
failure** on the previously observed three-dimensional Beltrami field. Both
legacy and corrected voxel runs fail the fixed pressure-monotonicity gate on
CPU and hardware Vulkan: pressure error rises from 8³ to 16³ before falling
at 32³. All other declared checks in this scoped comparison passed. The
original ordinary-solver benchmark remains failed under its own frozen rules.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/voxel-correction-beltrami-plan.md) uses the exact archived
initial populations and five previously observed grid/time-step settings. It
compares periodic all-fluid voxel states with both collision modes against the
analytical velocity and mean-free pressure and the archived rounded-weight
f64 evolution. These are not new independent physical cases. Pressure below is
the lattice equation-of-state pressure with its spatial mean removed.

| Mode and backend | Pressure error 8³ | Pressure error 16³ | Pressure error 32³ |
| --- | ---: | ---: | ---: |
| Legacy CPU | 3.9895% | 4.9071% | 1.1683% |
| Corrected CPU | 3.9893% | 4.9072% | 1.1690% |
| Legacy Vulkan | 3.9892% | 4.9070% | 1.1686% |
| Corrected Vulkan | 3.9892% | 4.9067% | 1.1706% |

Corrected CPU velocity errors decreased from 7.381% to 1.818% to 0.452%; the
fine-grid velocity and pressure errors met their individual limits. At N=16
with four times the nominal step count, absolute net relative mass drift fell
from `1.033e-5` to `1.09e-12` on CPU and from `1.033e-5` to `8.65e-13` on
Vulkan, meeting the separately declared mass-reduction check. This is endpoint
drift, not proof of exact conservation at every step. The pressure failure
persists despite that reduction; this comparison alone does not establish its
cause or exclude other numerical effects.

The CPU/Vulkan pressure and velocity comparisons, archived-f64 comparisons,
velocity-refinement and fine-grid divergence checks passed their fixed bounds.
For corrected CPU at N=16, nominal-to-2× and 2×-to-4× time-step pressure
changes were 4.51% and 2.43% of the analytical pressure norm; these were
reported rather than gated. This changes relaxation along with time step and is
not a temporal-order result. All five legacy CPU shifted-population outputs
matched the archived standalone centered CPU arrays bit for bit. The legacy
voxel Vulkan outputs were not bit-identical to that separate archived Vulkan
implementation; maximum absolute population differences across those five
cases were at most `4.43e-9`. This is a comparison of different execution
paths, and the discrepancy is retained rather than treated as an exact replay.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-correction-beltrami-audit.json)
reconstructed every saved final density and velocity from the centered
populations, checked archived input and f64 hashes, recomputed the analytical
references, divergence, mass and fixed gates, and reproduced all four failed
pressure-refinement checks. The four CPU/Vulkan one-step preflights agreed
with an independent f64 stream/collision calculation within `2.22e-9` per
population. Separate tests compare every saved analytical error against the
previously established reference implementation. A first test used a `1e-18`
absolute pressure-mean check, which was below observed floating-point roundoff;
its final `1e-16` test checks zero gauge without changing any scientific gate.

The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-correction-beltrami-results.json) preserves
source and output hashes, all 20 runs, preflights, timings and resource limits.
The hardware was an AMD Radeon RX 6600 XT with RADV Mesa 26.2.3. The 20-run
campaign took approximately 2.59 s; peak process RSS was about 47.2 MiB, and
peak sampled device-wide VRAM use was about 757 MiB. Device-wide sampling can
include other workloads and miss short peaks. These are small periodic cases,
not a general speedup claim. Raw arrays, exact executable, source snapshots,
logs and both audit versions remain local under
`data/direct-flow-validation/voxel-correction-beltrami-*`; the selected source
hashes do not cover the full dependency closure.

The example and focused solver tests pass Rust 1.88 and 1.95 checks and strict
Clippy, and the Rust 1.88 workspace check passes. The mass correction remains
opt-in. General pressure accuracy, anatomical boundary conditions, moving
walls, circulation coupling and clinical validation are still unestablished.
