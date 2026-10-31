# P2 ALE backflow stabilization

The pinned svMultiPhysics [boundary assembly](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/Code/Source/solver/physics/fluid/src/fluid.cpp#L21-L105)
uses relative velocity `r = u - w` when the mesh moves and a backflow
coefficient `beta`. Its boundary residual contribution is proportional to
`-beta * rho * min(r dot n, 0) * r`, evaluated on the explicitly supplied
Neumann face. The pipe input sets `beta = 0.2` and explicitly supplies an
inlet pressure. This is distinct from Heart's existing kinetic-pressure
boundary and from the separate face-averaged correction in upstream coupled
boundary code.

Add an opt-in selection of traction faces and nonnegative coefficient to
Heart's P2 fluid model. The nonlinear residual, Picard and Newton
linearizations, nonlinear convergence check, and energy ledger must include
the same boundary term using the ALE-relative velocity. Preserve the default
zero-backflow behavior and all existing error and work checks. Propagate the
selection through finite-strain FSI endpoint rebinding; checkpoint layouts
must preserve the exact configuration while retaining compatibility with
the existing default layout. Circulation compatibility remains a separate
validation requirement.

Validate before interpreting a pipe experiment: compare the pointwise
residual and analytic tangent against independently calculated values and
finite differences for incoming, outgoing and moving-mesh cases; verify
Picard and Newton on a pressure-driven fixture and check the uncondensed
boundary contribution and energy ledger independently. Test invalid face
selection, unsupported modes, cancellation, default compatibility and state
rebinding. A corresponding pipe run would still differ from the upstream
mesh, time integration, discretization and perhaps boundary semantics; this
work alone cannot establish cross-solver, physical or clinical agreement.

For the small fixed-mesh and translating-mesh fixtures, require independent
uncondensed momentum and free residual errors, quadrature differences,
traction-power differences and energy balances below `1e-10` in fixture
numerical units. Require the nonlinear solution variants to agree within
`1e-9` in velocity and require a nonzero change from the no-backflow baseline.
Exercise the midpoint linearization under the same thresholds. The selected
fixture is not a general quadrature-convergence or physiological test.

## Implemented and observed

The P2 model now accepts an opt-in coefficient and a unique subset of natural
traction faces. Its ALE residual, Picard and Newton linearizations, nonlinear
defect and traction-power ledger use the relative fluid/mesh velocity.
Finite-strain FSI preserves the selection when rebuilding and binding endpoint
models. The raw fluid checkpoint uses a version-2 layout when backflow is
enabled and retains the original version-1 bytes when it is disabled; tests
cover coefficient and face mismatches and a separate-process restart. The
checkpoint still requires trusted configuration and authenticated storage.

The [independent audit](evidence/p2-backflow-audit.json) passed fixed,
translating-mesh and midpoint synthetic fixtures with Picard, Newton and
line-search Newton. Their maximum momentum reconstruction error was below
`4.5e-17` and maximum free residual below `1.3e-13` in fixture numerical
units. Eleven corrupted-input mutations were rejected. A two-step synthetic
finite-strain FSI test checked rebinding and a nonzero effect relative to the
same case without backflow. The complete [compressed trace](evidence/p2-backflow-trace.json.gz)
and [receipt](evidence/p2-backflow-result.json) retain the evidence.
The broader 3D fluid regression passed all 41 tests.

The current pipe sequences were started from earlier binaries with backflow
disabled. No backflow-enabled pipe or circulation run has been validated.
The fixed quadrature has not been established accurate for arbitrary faces
where the sign of relative normal velocity changes within a face. Reference
units, upstream equivalence, refinement and clinical validation remain open.
