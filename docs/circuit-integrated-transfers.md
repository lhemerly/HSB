# Integrated connection transfers in closed circulation

`ClosedLoop::simulate_with_transfers` integrates each connection's cumulative
net transferred volume alongside the compartment volumes at the same adaptive
Runge–Kutta stages. The first requested time is the starting time, and every
transfer is zero there. Values are in m³, follow `connections()` order and are
positive from the connection's `from` node to its `to` node. Subtract two
cumulative values to obtain the signed volume transferred between those output
times. Opposing flows can cancel: this API does not separately measure gross
forward and reverse volumes, valve work or pressure-flow energy. The existing
volume-only solve remains available. Both methods check positivity at output
times, not at every internal integration stage.

The integration tolerances apply to both volume and accumulated transfer. For
long simulations, cumulative totals and subtraction of nearby totals warrant
their own accuracy checks; no general precision guarantee follows from this
experiment. The error controller includes the additional states, so its steps
and volume trajectory can differ slightly from a volume-only solve.

The separate [directional-transfer API](circuit-directional-transfers.md)
now integrates forward and reverse magnitudes independently. It does not
change this net-transfer API or establish pressure-flow energy.

The predeclared [verification plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-integrated-transfers-plan.md)
repeated the nine synthetic shunt/scenario cases with two adaptive settings.
Every case passed its sampled positivity, periodicity, conservation, node
balance, volume comparison and transfer-refinement checks. An independently
implemented fixed-step augmented ODE in ml/mmHg also passed at two reference
resolutions for the last two cycles. That reference starts from the saved
terminal state; it does not independently reproduce the earlier 498 cycles.
The largest node-balance residual across every recorded interval, including
the initial 398.4 s interval, was 3.77e-8 ml. The largest reference-transfer
discrepancy used 0.69% of its specified tolerance. See the
[campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-integrated-transfers.json) and independent
[archive audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-integrated-transfers-audit.json).

For the nominal toy circuit, integrated systemic/pulmonary/shunt mean flows
were 97.033/144.022/46.990 ml/s at baseline, 106.119/120.259/14.140 ml/s
after the fourfold resistance increase, and 110.272/110.272/0 ml/s after
closure. Across all scenarios, these means changed by at most 0.000214 ml/s
from the earlier 4 ms trapezoidal estimates. The previously observed
0.254 ml chamber residual arose from integrating the sampled instantaneous
valve flows; the integrated transfers instead account for the adaptive solver
stages. The small remaining difference between pulmonary flow and systemic
plus shunt flow reflects the nonzero cycle-to-cycle storage change and numerical
error, and is reported rather than set to zero.

On the local CPU the campaign took 14.44 s; the largest individual solver
process used 26,916 KiB peak RSS and 0.56 s. Source snapshots, exact binary,
raw outputs, reference trajectories, resource measurements and hashes are
retained locally. [Build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-integrated-transfers-build-checks.json)
passed formatting, tests and Clippy on Rust 1.88 and 1.99, and a workspace
check. The synthetic cases do not establish physiological, patient, anatomical
or clinical validity and do not resolve the separate 3D pressure failure.

The later [0D energy account](circuit-energy.md) adds model-specific stored
energy, activation and resistive dissipation, including retained long-run
failures and a separately tested window-refinement study.
