# Structural dynamics restart components

`DynamicBody::checkpoint_layout` encodes the fixed reference mesh, material,
mass, constraints and numerical options. `State::checkpoint_state` encodes a
committed state's time, displacement, velocity, acceleration, endpoint force
and energies. Both are deterministic little-endian byte sequences with
explicit size bounds and cancellation checks. The caller supplies both to
`DynamicBody::checkpoint_restore` on a matching body.

Restore requires exact layout and energy agreement, finite fields, stationary
constraints and a free-degree force residual within caller-specified absolute
and relative tolerances. It retains the saved acceleration and force rather
than replacing them with a new initial condition. Energy equality is
bit-exact; the caller must bind the data to a compatible solver build and
floating-point environment.

These components have no digest, authentication or rollback protection. A
test changes the saved time and demonstrates that a physically consistent
modified state can be accepted. Callers must bind the layout and state to a
trusted configuration, protect the complete envelope, enforce anti-rollback
policy and perform atomic storage. The library performs no file I/O.

`Circulation::checkpoint_layout` and `Circulation::checkpoint_state` provide
equivalent raw components for the 0D circuit and closed 1D network. The layout
binds circuit laws, network topology and solver settings, port bindings and
declared external links. Restore validates the volumes, network cells and
boundaries against that template. Pending external links remain pending; the
restored circulation cannot advance alone. The underlying network checkpoint
helpers do not accept cancellation during their own operation. The circulation
bytes also require an authenticated, anti-rollback envelope supplied by the
caller.

The P2 fluid component similarly records the deformed tetrahedral mesh, P2
node and element ordering, boundary and traction selections, gauge and model
options. Its state stores velocity, pressure, time and the optional uncondensed
momentum residual. `mesh_from_checkpoint_layout` reconstructs the mesh under
caller-supplied mesh limits; the caller rebuilds a model with trusted options
and selections before restoring the state. The raw residual's load and
time-discretization provenance cannot be established from these bytes alone.
They also require integrity, authentication and rollback protection from the
enclosing checkpoint. P2 and circulation trials can expose candidate states;
their raw component encoders do not attest that a candidate was committed.

A synthetic oscillator was split after seven of twenty steps. A writer and a
separate reader rebuilt the body and produced identical final state bytes to
an uninterrupted run. A nonmatching mortar-FSI fixture also reproduced its
next fluid and solid endpoint exactly after structural restoration. Separate
process tests also reproduce uninterrupted 0D/1D and P2 runs byte for byte. A
coupled fixture reconstructs all three physical components before its next
step, while retaining the previous port-pressure history in memory. Independent
parsers check the P2 mesh, node ordering and saved fields and reconstruct the
synthetic solid's strain energy and free-force residual. The
[component records](../../validation/structural-restart-v1/run.json) and
[P2 record](../../validation/fluid-restart-v1/run.json) contain those checks and
source inventories. The separate [FSI run checkpoint](tetra-fsi-checkpoint.md)
combines the components with interface binding, port history and run ledgers.
These synthetic checks do not establish general anatomical or clinical validity.
