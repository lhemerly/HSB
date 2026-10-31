# Sealed fluid pressure coupled to an inertial solid

The experimental `elastic_cavity::inertial` model couples the dynamic
small-strain tetrahedral solid to a sealed, spatially uniform compressible
fluid chamber. The caller supplies solid boundary faces, a reference fluid
volume and a constant fluid compliance. Positive gauge pressure acts opposite
the solid's outward face normals. The integrated face normals define both
nodal pressure forces and a **linearized** chamber volume; the caller must
establish that the selected faces and reference volume describe the intended
physical interface.

Each step uses bounded secant evaluations of the solid's Newmark response to
find a pressure satisfying the closed-fluid inventory equation. It checks
pressure and inventory residuals, solid acceptance, pressure-work agreement,
combined fluid and solid energy, and a worst-case coupled work budget before
returning a joint trial. A failed or cancelled step leaves the original state
unchanged. Each intermediate solid candidate must independently pass the
configured structural checks. The secant method can reject a case that exceeds
its pressure, iteration, strain or numerical bounds; a caller can retry from
the original state with a different timestep or settings.

An analytical one-degree coupled oscillator passes the fixed second-order
timestep, inventory and energy tests, including negative gauge pressure and
nonzero initial wall velocity. A separate two-tetrahedron, ten-free-degree
case was independently assembled as a dense coupled Newmark system. All 50
saved steps passed the declared comparison and conservation limits; the
largest inventory and combined-energy discrepancies were `2.23e-16 m³` and
`3.47e-18 J`. Three pressure evaluations sufficed at each step of that case.
The [verification record](../../validation/inertial-cavity-verification-v2/verification.json)
checks exact repeated fixtures, selected source and executable hashes, process
limits and a repeated dense audit. The selected source snapshot is not the
complete dependency closure.

This is two-way feedback between a lumped fluid pressure and a solid with
inertia. It has no resolved 3D fluid momentum, moving-mesh flow, valves, fluid
inertia, physiological material calibration or clinical validation. The
linearized volume and constant compliance are modeling assumptions, not a
general anatomical cavity description. General 3D pressure boundaries and
full fluid–structure interaction remain open.
