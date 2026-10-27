# Lumped-circuit energy accounting: fixed plan

This plan is fixed before implementation and simulation. For the existing
closed 0D circuit only, derive an algebraic energy identity from its actual
pressure laws and resistive links. For stressed volume `s = V - V0`, a vascular
compartment stores `p_ref*s + s²/(2C)` J, and a chamber stores `E(t)*s²/2` J.
The arbitrary energy zero is `s=0`. Chamber activation contributes
`0.5*E'(t)*s²` W; a link dissipates `(p_from-p_to)*q` W with the model's
finite forward/reverse resistance. These are idealized model quantities. The
activation term can have either sign and is not metabolic work; there is no
inertia, wall viscoelasticity, resolved valve motion, myocardial mechanics or
fluid kinetic energy. This does not establish 3D port or FSI power balance.

Integrate volume, signed net connection transfers, cumulative nonnegative
connection dissipation and signed cumulative chamber activation work in the
same adaptive stages. Report stored energy separately at each sample. Since
the integrator has one volume tolerance, scale energy states by a caller-set
positive finite pressure in Pa: `energy / pressure_scale` has units m³. The
physical absolute error scale for an energy state is therefore
`pressure_scale * absolute_tolerance`; relative tolerance also applies. Report
the scale, cumulative values from zero at the initial requested time, step
counts and units. Reject invalid inputs, failed solves and nonfinite outputs;
sampled positivity only. Preserve independent volume-only and transfer APIs.

Test the passive two-compartment analytical relaxation including dissipation,
reversed flow, nonzero start, invalid scale, and budget failure. Check chamber
activation derivative against finite differences away from phase boundaries and
the complete closed-system identity `delta(storage) = activation -
dissipation` for time-varying elastance. Treat rounding at exact phase
boundaries explicitly; neither the active term nor stored energy alone is
cardiac output or useful pumping work.

Re-run all nine synthetic shunt/scenario cases for 500 cycles with the same
initial conditions and two integrator settings in the preceding
[transfer plan](circuit-integrated-transfers-plan.md), using a fixed energy
pressure scale of 100 mmHg. Preserve both sampled trajectories. Check sampled
positive volumes, total-volume drift <=1e-9 relative, and balance on every
adjacent output interval within `1e-9 J + 1e-9*(abs(delta U)+abs(delta W)+
abs(delta D))`. Check dissipation is nondecreasing within 1e-12 J roundoff.
Compare volume samples with the archived transfer run using its existing
`0.01 ml + 1e-4*max(V)` tolerance. Independently reimplement the equations and
integrate only the last two cycles from the new saved state using fixed-step
RK4 at 0.00025 s and 0.000125 s. Compare the reference refinements and both new
solver settings for every per-component activation and dissipation integral
relative to the last-two-cycle start, at all saved times, within
`1e-8 J + 1e-4*max(abs(reference work))` per component. The reference is not an
independent reproduction of the 500-cycle equilibration. Report final-cycle
activation, dissipation and stored-energy change, and variation across
scenarios; do not rank or infer clinical benefit from them.

Retain all raw outputs, reference trajectories, source and binary hashes,
errors, resource measurements and failed runs. Use <=120 s/process, <=2 GiB
RSS, <=1800 s campaign and <=1 GiB output. Use synthetic inputs only; no upload
or publication. This is a 0D bookkeeping check, not validation of the
unresolved original 3D pressure failure or of any cardiac intervention.
