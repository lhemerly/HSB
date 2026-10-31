# Mixed-traction tetrahedral experiment plan

Add an explicitly selected set of exterior faces with piecewise constant vector
tractions. All vertices on the remaining exterior faces receive prescribed
velocity, including shared edges. Integrate traction against the P1 trace;
the MINI bubble trace is zero. Use the natural traction for the implemented
viscous operator, `(mu grad u - p I + gamma div(u) I)n`, with gamma zero
when grad-div is disabled; this is not the symmetric Cauchy stress.
Traction fixes the pressure level, so retain every pressure equation and do not
pin a gauge. Reject a face selection that leaves no free velocity degree of
freedom through which constant pressure acts. Compute net flux from the solved
field and enforce the configured flux tolerance. Existing fully prescribed
velocity behavior and its gauge remain unchanged.

Check zero flow under uniform external pressure and a nonzero, divergence-free
affine transient manufactured field with exact traction on a planar outlet.
Compare dense and sparse modes, check absolute pressure, weak continuity and net
flux, and test invalid selections, finite inputs, cancellation and rollback.
This is a basic synthetic mixed-boundary check. It does not validate realistic
outlet coupling, backflow stability, general nonlinear flow, patient anatomy,
or any previously failed accuracy gate.
