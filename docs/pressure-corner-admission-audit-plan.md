# Corner-node admission and archived topology equivalence

Audit the existing aligned x-phase-zero and x-phase-`+0.17` shifted-wall
cases against the saved unshifted-wall cases. Do not run a new simulation or
change prior gates. First determine whether the eight previously changed
links coincide with the required interior link of a pressure node. If so,
trace the existing reciprocal barrier and pressure-node admission checks;
blocking such a link cannot simply be assumed to be an admissible
`PressureDomain` configuration. This is a source-level conclusion unless an
actual constructor execution is separately recorded.

Construct the node-set edit that turns each shifted topology into the saved
unshifted topology while keeping its original interior cells. Independently
verify the resulting masks, node mappings, pressure fractions, pull topology
and initial populations against the archived unshifted runs. For x phase
zero, compare the saved f64 eight-link reroute with the saved unshifted f32
CPU and Vulkan fields on the same interior cells at all three timestep
settings. Require velocity and mean-free pressure differences <=1% of the
shifted-wall analytic norms, and each port-flow difference <=1% of analytic
flow. Verify all inputs and numerical comparisons independently.

For both cap phases, report the saved unshifted f32 fields evaluated against
the shifted-wall analytic reference, together with the original velocity,
pressure, flow, mass, Mach, timestep sensitivity and backend parity gates.
This is a post-hoc reference/topology substitution; the saved executions
were not created with shifted-wall geometry metadata and do not prove that
the edited nodes are geometrically correct. It tests whether a structurally
admissible archived topology has behavior consistent with the f64 lead,
not a new clinical or general 3D solver validation.

Retain exact inputs, hashes, code, per-case gates and failures. Limit the
analysis to 180 s, 2 GiB RSS and 100 MiB per file. No new solver outputs or
anatomical simulations are created.
