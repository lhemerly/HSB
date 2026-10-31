# Experimental compact pressure and reservoir coupling

`hemo_coupling::sparse_pressure_reservoir` connects every port of a committed
compact pressure-node state to a caller-supplied compliant vascular reservoir.
This is a CPU-only, one-lattice-step staggered research method. It does not
establish anatomical boundary accuracy, interface energy conservation, 1D
network coupling, physiological behavior or clinical validity.

At each step it first probes the 3D solver using current reservoir pressures.
Each port's outward mass is added to its reservoir at the fixed solver reference
density. The solver is then rerun from the same pre-step state with the updated
end-of-step pressures. The implementation checks per-port probe/corrected mass
transfer, actual cap-pressure roundtrip, solver acceptance, positive volumes,
and a closed-system mass ledger that includes interior fluid storage and
numerical collision mass. Pressure times nominal transfer is recorded as a
diagnostic, not complete interface work. The solver now exposes a cap-pressure
residual operation; experimental fractional caps use interpolation between
the adjacent interior and ghost densities.

A coupled trial is atomic: the original state remains unchanged on cancellation,
solver rejection, invalid pressure or volume, insufficient work budget, or ledger
failure. The staged solver state is not exposed; only successful coupled commit
returns a new state. Split trials retain the running sum of absolute collision
mass relative to the original interior mass. `State::new` starts a fresh
accounting window and is not a checkpoint restoration API. Cancellation is
cooperative at solver and coupled-step checks; the probe is recomputed for the
corrected trial rather than retargeted.

Synthetic tests run a cut, labeled, voxel-mapped cube through two reservoirs,
check exact split replay and rollback, and exercise collision-source limits.
A separate three-port fixture reconstructs each step using the solver's public
interfaces and checks the reservoir and mass accounting. An aligned eight-cell
channel compares both collision modes with the existing aligned-channel
reservoir implementation: its final populations match exactly and per-step
transfer and reservoir volumes agree within the test tolerances. This is a
comparison with another numerical implementation, not an independent fluid
solution or an accuracy/refinement study. Physical pressure, volume and
compliance values in these tests are authored synthetic inputs.

The method has not been tested on the unavailable coronary data or a hardware
GPU, and no clinical output or patient prediction should be inferred. The
existing [cut-to-voxel restrictions](cut-voxel-pressure.md), known pressure
refinement failures and unverified source-unit conventions remain in force.
