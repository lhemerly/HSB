# Pinned pipe solid material comparison

Heart's neo-Hookean/Miehe material and the pinned svMultiPhysics solid source
produce matching first Piola stresses for seven selected finite deformation
states. An independent reconstruction of the upstream stress expression also
agreed with one Heart tangent action per state, using centered finite
differences. The [predeclared plan](svmultiphysics-material-parity-plan.md),
[recorded Heart output](evidence/svmultiphysics-material-parity-result.json)
and [audit](evidence/svmultiphysics-material-parity-audit.json) give the cases
and tolerances. Across these cases the maximum absolute stress discrepancy was
`2.39e-9` in the numerical pressure unit; the largest scaled tangent-action
discrepancy was `1.23e-9`. Four corrupted inputs or outputs were rejected.

The pinned source derives shear and bulk moduli from Young's modulus and
Poisson ratio in [read_files.cpp](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/Code/Source/solver/read_files.cpp#L2233-L2251)
and [defaults the penalty](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/Code/Source/solver/read_files.cpp#L2311-L2315)
to that bulk modulus when no override is given. Its
[neo-Hookean parameter mapping](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/Code/Source/solver/set_material_props.h#L20-L25)
sets `C10 = μ/2`. The source's [isochoric projection](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/Code/Source/solver/physics/solid/src/mat_models.cpp#L212-L223)
and [M94 pressure](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/Code/Source/solver/physics/solid/src/mat_models.cpp#L1386-L1389),
[combined in its solid stress](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/Code/Source/solver/physics/solid/src/mat_models.cpp#L352-L360),
lead to the same pointwise stress expression as Heart for the chosen model and
parameters. This is a source-equation comparison: svMultiPhysics was not run,
and its assembled tangent and full solver were not independently compared.

To reproduce:

```sh
cargo run --release -p hemo-mechanics --example svmultiphysics_material_parity --locked -- /tmp/heart-material-result.json
python3 scripts/audit_svmultiphysics_material_parity.py /tmp/heart-material-result.json /tmp/heart-material-audit.json
```

The output paths must not already exist. These selected material checks do not
resolve the pipe's physical units, fluid/mesh and time discretization
differences, failed coupled attempt, earlier pressure gates, or clinical
validation.
