# Version-2 vascular compliance action

Add an explicit `scale_vascular_compliance` action to the native 0D comparator
and version-2 synthetic manifest. Multiply the selected vascular compartment's
SI compliance by a caller-provided finite positive factor. Preserve its pressure
reference and unstressed volume, every other compartment, all connections,
scenario initial volumes and the baseline model. Reject invalid indices,
chamber targets, zero, negative, nonfinite, underflowing and overflowing values
as isolated candidate failures; suppress differences for unsuccessful runs.
The change is an idealized constitutive parameter, not a device, surgical repair
or anatomical material model.

Apply candidate actions through one shared transformation for the numerical
solver and candidate pressure-volume reconstruction. Version-1 contracts remain
unchanged. Validate native, local bundle/replay, version-2 sensitivity, HTTP and
MCP behavior, including sampled work using the modified compliance, failure
isolation, strict request schemas and prior numerical budgets. Verify against
an analytical two-compartment relaxation solution and an independently built
scaled circuit. These numerical checks do not establish physiological or
clinical validity. Any subsequent scenario-grid study has separately fixed
inputs and tolerances and is not an independent patient holdout.
