# Pinned pipe solid constitutive source comparison

Compare Heart's finite-strain neo-Hookean/Miehe material response with the
equations in pinned svMultiPhysics commit
`100b5ac4ea54e501e7750efb669339c63963fc14`. Use the pipe input modulus `1e7`
and Poisson ratio `0.3`, and a fixed set of positive-determinant deformation
gradients covering identity, rotation, dilation, uniaxial strain, shear and
mixed deformation. A Heart example records first Piola stress and one tangent
action per case. Independently reconstruct the upstream second Piola stress
from its isochoric projection and M94 volumetric pressure, convert it to first
Piola stress, and compare with the recorded Heart stress. Also compare Heart's
tangent action with a centered directional finite difference of the upstream
stress expression at step `1e-6`.

Before running, require stress error at most `1e-7` plus `1e-12` times the
stress scale, and tangent-action error at most `1e-6` times the
maximum of one and the tangent scale. Check all inputs and outputs are finite,
all deformation determinants positive, and the exact cases and parameters
match. Preserve the pinned upstream source references and the recorded result.
This checks selected pointwise constitutive expressions; it is not execution
of svMultiPhysics, whole-solver equivalence, a mesh convergence study, or a
coupled FSI acceptance result.
