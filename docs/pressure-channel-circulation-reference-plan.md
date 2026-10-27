# Independent linear reference and multiscale refinement

Freeze before calculating the reference or running new coupled cases. The prior
three-domain study tested internal 1D/circuit timestep sensitivity at one
already-observed 12³ lattice size; it did not independently verify physical
accuracy or vary the 3D resolution. Retain that result, the failed strict
orientation assertion and the original Beltrami and legacy-coupling failures.

Construct an independent **linearized** model of the same synthetic topology:
two compliant reservoirs with a direct 5e6 Pa s/m³ resistor in parallel with
an unsteady Stokes channel and a compliant 1D vessel. The channel uses odd sine
modes for the infinite-span, two-wall channel, with pressure difference driving
each mode. The 1D vessel uses the square-root tube law linearized around its
reference area 9e-6 m² and pressure 0.3 Pa, density 1060 kg/m³, viscosity
0.004 Pa s, stiffness 100 Pa, length 0.01 m, and 1e6 Pa s/m³ resistive ports.
Pressure is cell-centered and volume flow is face-centered; discretize the
linearized conservation/momentum equations independently of the production
MacCormack code. Use zero initial velocity/flow, uniform 1D reference pressure,
reservoir compliance 3.5e-7 and 7.5e-7 m³/Pa, and the frozen channel length
and initial reversed pressure gradient 140 Pa/m. A dense matrix exponential
via independently assembled eigenmodes is permitted; record numerical residuals
and eigenvector conditioning. The model intentionally omits nonlinear and
compressible effects, so disagreement is not automatically a code defect.

Freeze references for 12³/123 and 24³/492, 984, 1968 over 0.12 s, at the
original quarter-step phases. Pressure and 1D port flow are sampled at the
end of the lattice step; channel flow is sampled at its midpoint. Normalize
pressures by the respective initial channel pressure difference and all flows
by 1e-7 m³/s. Before running the new lattice cases require 32-to-64 channel
mode and 64-to-128 1D-cell maximum normalized phase differences each <=0.002;
require total linearized reservoir-plus-vessel storage drift <=1e-12 m³ and
finite, stable eigenvalues. Retain a failed reference as failed; do not adjust
thresholds. Capture source hashes and reference outputs before solver runs.

Replay the frozen 12³ and 24³ channel initial populations with the same 16-cell
nonlinear 1D network, 0D circuit and corrected collision mode at maximum
1D/circuit step 0.000125 s. Run 12³/123 and 24³/492, 984 and 1968. For all
four cases require maximum phase errors <=0.05 for reservoir pressures,
channel inlet/outlet flows and 1D port flows against the converged linear
reference. Require 24³/492 maximum phase pressure and channel-flow errors
strictly below 12³/123 under the case-specific normalizations. On the 24³
cases require the 2x-to-4x final pressure-difference and outlet-flow changes
<=0.02 and no greater than nominal-to-2x changes. These mixed spatial/timestep
checks are not proof of numerical order. At every step retain the earlier
positive-state, Mach, pressure roundtrip, probe, channel/global mass and
cumulative collision-source budget checks. Require the 12³ history and final
field to exactly replay the earlier frozen 0.000125 s multiscale case.

Use an independent audit to reconstruct source, pressure, field masses,
network and circuit balances and all phase/gate metrics from archived data.
Separately validate the reference using a distinct time integrator for its
finite-dimensional linear model where practical. Capture all source/binary
hashes, failed runs, process time and memory. Use <=120 s and <=2 GiB per
process, 1800 s overall and 1 GiB output. Do not change tolerances after
observation, and do not call the linearized model or results clinical, general
anatomical, GPU, strong-coupling, FSI, or validation of the original failed
Beltrami gate.
