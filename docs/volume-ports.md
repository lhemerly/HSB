# Volume boundary observations for multiscale coupling

`hemo_fields::ports` reduces supplied SI velocity and pressure fields on an immutable tetrahedral mesh into explicit boundary observations. This is the 3D boundary reduction needed by a circulation coupling adapter. It does not yet exchange numerical stages with the 0D/1D solvers, impose boundary conditions, or produce pressure from the experimental velocity-only surrogate.

## Boundary identity and admission

`BoundaryPartition::new` takes one role for every external triangle in the volume mesh's existing boundary order: `Wall`, `Symmetry`, or `Port(u32)`. A single exhaustive role vector makes omissions and overlapping classifications unrepresentable after admission. Port IDs belong to the caller and remain unchanged during flow reversal. Results are sorted by ID, not by inlet/outlet sign.

Each port must be an edge-connected topological disk. The mesh already admits an oriented two-manifold exterior; the port checks connectivity, degree-two rim vertices and Euler characteristic one. Disconnected patches, closed components, annuli and pinched rims are rejected. This is a topology check, not anatomical labeling, geometric embedding or planarity certification. Curved triangulated ports are permitted and use each triangle's own outward normal.

The partition borrows the exact volume mesh. An observation in turn borrows the exact partition, retaining its mesh and role identities. Public accessors expose immutable slices or copies. Nodal input arrays must follow that mesh's original vertex order. The caller is responsible for providing arrays associated with that geometry; equal array length alone cannot prove physical correspondence.

Default limits are one million external faces, 4,096 ports and three million port-edge visits. Construction bounds allocations before grouping and limits topology work. Face indices must fit `u32`. Cancellation is checked at bounded traversal intervals and before returning a completed object. A fully closed domain with no ports is supported.

## Physical quantities and sign conventions

Inputs are typed SI velocity and pressure, with geometry in metres. Pressure is required; no pressure, unit conversion or gauge is inferred. For every port with area `A` and outward-from-fluid normal `n`, the module computes:

* Volume flow `Q = integral(u dot n dA)`, in m³/s, positive leaving the 3D domain.
* Area-mean pressure `P = integral(p dA) / A`, in Pa, retaining the supplied gauge.
* Outward pressure power `W = integral(p u dot n dA)`, in watts.

Velocity and pressure are P1 on each external triangle. Their area means integrate exactly at the centroid. Their product is quadratic, so pressure power uses the three edge midpoints with equal area weights. The independent validator instead uses analytic barycentric second moments:

```text
integral(p u.n dA) = A/12 * ((sum_i p_i)(sum_i u_i.n) + sum_i p_i u_i.n)
```

Pressure power is generally different from `P * Q`. Opposing flows can yield zero net flow and nonzero pressure power. The module therefore retains the integral and never divides by net flow to invent a flux-weighted pressure. Adding a uniform pressure gauge offset `g` leaves `Q` unchanged, shifts `P` by `g`, and shifts `W` by `g Q`.

This pressure power excludes kinetic-energy transport and viscous work. Reporting it does not establish a complete energy-conserving coupling scheme. A downstream solver must choose and validate its interface conditions and pressure convention explicitly.

Wall and symmetry observations report signed flow and the maximum absolute nodal normal velocity. Opposing wall leaks can cancel in net flow, so both diagnostics are retained. Zero nodal normal velocity proves impermeability of the P1 field on each planar face; it does not establish no-slip tangential velocity or physical boundary correctness. No velocity is projected or repaired.

All totals use compensated summation. Non-finite inputs, dimensions, arithmetic overflow, resource excess and cancellation return structured errors with no partial observation.

## Validation and remaining integration

The [acceptance record](evidence/volume-ports-checks.json) pins 255 source/contract/fixture/script files and twelve successful commands. **18 focused `hemo-fields` tests pass on Rust 1.99 and Rust 1.88**, including seven new port tests. Full-workspace Clippy with warnings denied and formatting pass on both toolchains. The [independent NumPy record](evidence/volume-ports-independent.json) passes **64 checks** of the four [authored boundary cases](evidence/volume-ports-workflow.json).

All 250 preceding source files outside `hemo-fields/src/lib.rs` remain unchanged; that file differs only by the module declaration. Existing physical-field outputs [match the preceding snapshot exactly](evidence/volume-ports-fields-frozen.json) after excluding wall-time measurements. Full-workspace tests, hardware and trained-inference checks remain historical evidence from the preceding checkpoint, not fresh runs for this module. No dependencies or generated transport/retention contracts changed.

Development logs retain an initial failed negative test: its very large velocity still produced finite pressure power. The corrected fixture supplies both sufficiently large velocity and pressure to exercise actual arithmetic overflow; the implementation continues to accept finite results rather than imposing an undocumented magnitude cutoff.

The tests exercise constant-flow signs and pressure work, flow reversal without relabeling, zero-net-flow counterflow, analytic quadratic integration under refinement, pressure gauge shifts, rigid motion, topology rejection, leaking walls, fully closed domains, limits, cancellation and non-finite/overflow rejection. The executable `volume_ports` emits four authored SI cases for the separate NumPy validator:

```sh
cargo run --release --locked -p hemo-fields --example volume_ports -- NEW.json
python scripts/validate_volume_ports.py --input NEW.json --output NEW-check.json
```

The fields are authored integration fixtures, not Navier–Stokes solutions or patient evidence. Full 0D/1D/3D time integration, pressure-capable trained outputs, geometry/port correspondence through interventions and API transport remain unfinished.

## Pressure-capable model dependency

The [deep vectorised operator method](https://arxiv.org/html/2410.11920v2) predicts pulsatile velocity and pressure from steady velocity/pressure priors and boundary conditions. Its [public implementation](https://github.com/sukjulian/deep-vectorised-operators) was inspected at commit `1ad5df10d3378038db7bc1ad4f26feb7ae5fa41b`: the tree contains code, a license, README and illustration; the releases list is empty. No trained weights or dataset download was found in that inspected repository. Code references a locally supplied `trained_parameters.pt` and HDF5 data. This is not a claim that assets do not exist elsewhere.

The [LaB-GATr repository](https://github.com/sukjulian/lab-gatr) was inspected at `5f9f51706533db461f86e33c0a4c64f61c482d35`; its `data/README.md` identifies the supplied `.pt` files as evaluation metrics, not model checkpoints. Neither inspection resolves the existing SEGNN model's units. Research inventory snapshots are retained under `data/volume-ports-validation/research`.

The companion [flow prescription interface](volume-flow-conditions.md) constructs sparse port velocities from an explicit profile and signed SI flow. Together these modules provide observation and prescription boundaries; they do not implement a coupled 3D solver.
