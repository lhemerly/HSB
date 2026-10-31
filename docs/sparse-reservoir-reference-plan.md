# Compact pressure-reservoir independent-reference check

Fix this plan before the run. Evaluate the opt-in rest-mass-corrected compact
CPU pressure/reservoir coupling on the same already observed synthetic channel
family and thresholds in [the original plan](pressure-reservoir-coupling-plan.md).
The five fixed cases are `N=8/91`, `16/363`, `32/1450`, `16/726` and `16/1452`
steps over 0.2 s. Generate the analytic pressure-gradient initialization from
the current code rather than claim identity with unavailable archived arrays.
The channel is aligned with halfway walls, density 1060 kg/m³, viscosity
0.004 Pa s, height and square cross-section 0.004 m, and two reservoirs each
have compliance `5e-7 m³/Pa` and unstressed volume `1e-4 m³`. Pressure
difference initially equals `100 Pa/m` times `(N-1)*0.004/N`.

Construct the independent incompressible, unsteady channel/two-reservoir modal
reference before running the compact cases. Solve the constant linear ODE by
matrix eigendecomposition, independently of the Rust lattice solver. Compare
32 versus 64 modes and check the 64-mode result against the separately coded
32,000-step RK4 reference from `reference_pressure_reservoir.py`; each must
agree to 0.001 of the corresponding initial pressure difference or peak
reference phase flow. Save and hash the converged reference and its inputs.
Quarter-phase pressure is sampled at step end and flow at the link transfer's
step midpoint, as in the original plan.

Keep the original 0.10 fine-grid error bounds, decreasing 8→16→32 pressure
and flow errors, and nonincreasing 16-grid nominal→2x→4x endpoint differences
with the 2x→4x difference at most 0.02 of each reference normalization. The
changing timestep also changes lattice relaxation, so this is a sensitivity
check, not pure temporal-order proof. Preserve each failure. Every coupled step
must meet the existing pressure, interior-mass, global-mass and Mach bounds;
use the separate `1e-8` relative absolute collision-source cap and report any
case rejected by that cap. A rejected case does not become a pass or disappear
from the campaign.

Run each CPU process under 120 s wall and 2 GiB RSS, cap retained outputs at
256 MiB, require at least 2 GiB free and keep failures and logs. Snapshot selected
sources and hashes, binary, reference, raw initial/final populations and per-step
histories. Independently recompute reported phase metrics and gate decisions
from the saved histories and reference; verify input/output identities and
resource records. These already observed aligned development cases do not
establish new-geometry generalization, 1D network coupling, GPU execution,
anatomical correctness or clinical validity. The earlier failed legacy and
Beltrami gates remain unchanged.
