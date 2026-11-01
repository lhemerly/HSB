# Experimental activation-driven static mechanics

`hemo-sim electrical-mechanics` takes a completed `hemo-sim electrical` run and its original VTU mesh, then calculates one static solid equilibrium driven by the recorded first-activation times. The electrical calculation and the mechanics solver are Heart's experimental implementations; this command does not run an external electromechanics solver. It is a research preview, not a beating-heart simulation or software for diagnosis or treatment.

## Synthetic example

Build the runner and execute the electrical slab case as described in [the electrical runner](electrical-cli.md), choosing a new private directory such as `/tmp/heart-electrical-run`. Then choose another new output directory:

```sh
./target/release/hemo-sim electrical-mechanics \
  --mesh examples/electrical/br77-slab-r2.vtu \
  --electrical-run /tmp/heart-electrical-run \
  --config examples/electrical/br77-static-mechanics.json \
  --output /tmp/heart-mechanics-run

# Optional independent numeric audit, requires Python 3 and NumPy (not needed by the runner):
python3 scripts/audit_electrical_mechanics_demo.py \
  examples/electrical/br77-slab-r2.vtu /tmp/heart-electrical-run /tmp/heart-mechanics-run
```

The example's 625 nodes and 2,304 tetrahedra represent an artificial slab, not a heart or patient. Its material, tension and boundary conditions are illustrative, not calibrated. A synthetic one-tetrahedron integration test separately checks the calculated displacement against the analytical equilibrium stress equation. An independent NumPy reconstruction of the supplied slab output checked pulse values, VTU arrays and the assembled free-node equilibrium residual: 2.24e-13 N against a 1.92e-12 N target, with maximum displacement 1.14e-5 m. These checks do not establish physiological accuracy, mesh convergence or agreement with an independent electromechanical solver.

## What is calculated

For each cell, the code averages over its four nodes the pulse `peak_tension_pa * sin(pi * elapsed / pulse_duration_s)^2`, where `elapsed = sample_time_s - first_activation_time_s`; the contribution is zero before activation, after the pulse, and for unactivated nodes. This is a prescribed heuristic, not a validated excitation–contraction law. Sample time must lie inside the recorded electrical run. Only the first recorded activation is available; repeated beats are not modeled.

Each cell receives that tension and the same caller-supplied **unit** reference fiber. The solid is a compressible isotropic neo-Hookean/Miehe material with a single Young's modulus and Poisson ratio. The command solves static equilibrium, starting at zero displacement, without external pressure, fluid loads, inertia or electrical feedback. Every node in the SI clamp box has all three displacement components fixed at zero; other nodes are free. The box must contain some but not all nodes. Poor constraints, difficult materials, distorted geometry or excessive work may cause the solver to reject the case. Near-incompressible linear tetrahedra may lock. A converged numerical residual does not verify realistic behavior.

The solver's free-residual target is `max(1e-18 N, 1e-6 * initial_free_residual)`. Nonzero initial residuals below `1e-18 N` are rejected; zero-load cases may return zero displacement. The receipt includes the initial and final residuals and target. Limits include 5,000 nodes, 25,000 cells, 100 million estimated cell applications and a 120-second cooperative calculation deadline. The solver may reject smaller meshes when the estimated work exceeds the limit; file I/O is not a hard deadline.

The supplied mesh and saved electrical config and activation CSV must match the hashes and node counts in the electrical receipt; activation coordinates must match the converted mesh in the same order. These checks detect mismatches, but hashes are not authenticated and do not verify data origin or correctness. Mesh units, fiber, material, clamp and provenance are caller assertions. Retain the original mesh privately.

## Outputs

The new owner-only output directory contains the supplied `config.json`, nodal `displacement.csv` in metres, per-cell `tension.csv` in Pa, and `mechanics.vtu`. The VTU stores reference coordinates, a point vector `displacement_m` and the cell scalar `active_tension_pa`; apply a displacement warp in a suitable viewer to inspect the deformation. Its arrays are checked numerically in tests, but visual rendering has not been verified. `run.json` is written last and records input/output hashes, residuals, iteration counts and the declared limitations; a failure while writing can leave an incomplete directory. Inputs and outputs may contain sensitive geometry and are not de-identified or approved for identifiable patient data.

## Still needed

A separate [one-way dynamic runner](electrical-dynamics-cli.md) is available with a synthetic slab check.

Independent external electromechanics comparison, realistic anatomy and fiber fields, physiologically calibrated material and activation, pressure and circulation loading and two-way coupling, systematic spatial and temporal convergence, patient-data registration and uncertainty, and application-specific clinical validation all remain open. External electrical comparison is separately blocked by the unavailable CEPS/openCARP runtime described in [the comparison plan](ceps-br77-comparison.md).
