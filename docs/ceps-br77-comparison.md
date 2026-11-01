# CEPS comparison candidate for Beeler–Reuter tissue

On 2026-10-31 we reviewed the CEPS 26.09 documentation as a potential
independent counterpart for Heart's synthetic Beeler–Reuter slab. CEPS
provides [monodomain finite elements](https://carmen.gitlabpages.inria.fr/ceps/monodomain.html),
[BR77](https://carmen.gitlabpages.inria.fr/ceps/ionicModels.html) and
[convergence tools](https://carmen.gitlabpages.inria.fr/ceps/inputYaml.html).
The documented default BR77 initial states and four parameters match the
values in Heart's isolated-cell implementation. That agreement is an input
check, not evidence that the implementations or outputs agree. No CEPS run,
field comparison or independent tissue validation has been completed.

An [upstream single-cell trace comparison](ceps-br77-cell-reference.md) identified three gate-rate convention differences. HEART now offers an explicit CEPS-rounded option for a better-matched future tissue experiment; the original CellML convention remains the default. This is not a CEPS tissue run.

## Candidate continuous-model mapping

CEPS documents `sigma_i = lambda sigma_e` and monodomain diffusion
`sigma_i / ((1+lambda) A_m C_m)` with `A_m` in cm⁻¹, `C_m` in µF/cm²,
conductivity in mS/cm, and time in ms. The following is a **derived candidate**
for Heart's existing slab, not yet an executed CEPS configuration:

| Quantity | Heart numerical case | Candidate CEPS value |
| --- | --- | --- |
| Cell capacitance | 0.01 µF/mm² | 1 µF/cm² |
| Membrane area/volume | folded into effective diffusion | 1000 cm⁻¹, selected for this mapping |
| Intra/extra conductivity ratio | effective tensor specified directly | `lambda = 1`; equal intra/extra tensors |
| Intracellular tensor | effective `diag(1.15e-4, 1.5e-5, 1.5e-5)` m²/s | `diag(2.3, 0.3, 0.3)` mS/cm |
| Stimulus | inward +0.5 µA/mm² per cell in the x <= 1.5 mm region, projected to nodes using lumped volumes | The original mathematical `I_app = -50` candidate was **wrong for CEPS's input convention**. The inspected 25.07.04 BR77 source uses a positive input of +50 µA/cm² for +0.5 µA/mm² inward stimulation. Apply projected fractional amplitudes per node, as described in the [source-informed mapping](ceps-stimulus-mapping-plan.md); this remains unexecuted. |
| Geometry | 0.006 x 0.001 x 0.001 m | 0.6 x 0.1 x 0.1 cm, with stimulus region x <= 0.15 cm |
| Activation | first upward crossing of -40 mV | matching -40 mV crossing; verify CEPS tracking semantics |

For this selection, `D[m²/s] = 0.1 * sigma_i[mS/cm] /
((1+lambda) A_m[cm⁻¹] C_m[µF/cm²])`. The 0.1 factor combines
mS/µF = 1000 s⁻¹ and cm² = 1e-4 m². For example, `0.1 * 2.3 / (2 *
1000 * 1) = 1.15e-4 m²/s`. This algebra does not prove CEPS interprets an
input file or stimulus sign as assumed.

## Shared Heart mesh export

A research-only exporter uses the same Rust mesh generator as the Heart tissue
tests and writes ASCII `slab.vtk`, companion `slab.vtu` and `manifest.json` to
a new directory:

```sh
cargo run -p hemo-electrophysiology --example export_br77_slab --locked -- 4 /tmp/heart-br77-slab-r4
python3 scripts/check_br77_slab_export.py /tmp/heart-br77-slab-r4
```

The accepted refinement factors are 1, 2, 4 and 8, corresponding to cubic
cell sizes 0.5, 0.25, 0.125 and 0.0625 mm. File coordinates are meters, so
CEPS's documented centimeter convention requires a candidate `geometry.scale`
of 100. CEPS documents legacy `.vtk` as a readable mesh format; standalone
`.vtu` is not listed as a mesh input, so `slab.vtk` is the candidate CEPS
input and `slab.vtu` is retained for Heart-side verification. The positive
integer `stim_region` cell attribute is 1 for cells wholly in the source
region and 2 elsewhere. The export contains only volume tetrahedra, with no
explicit boundary triangles; CEPS documents boundary elements for imposed
boundary conditions, so confirm that its natural no-flux treatment works with
this mesh or add and validate boundary elements. Attribute interpretation,
including transfer to nodes and assembled load, has **not** been tested.

An independent Python audit checked that legacy VTK and VTU have identical
points, cells, types and labels, and checked counts, indices, orientation,
extent and integrated volume at all four resolutions. Controlled label,
connectivity and header corruptions were rejected. Heart's VTU reader
admitted the 0.125 and 0.0625 mm files under the explicit meter declaration;
the audit checked its decoded point and cell bytes against the exported XML.
The [receipt](evidence/ceps-br77-slab-export-v2.json) records source, artifacts
and checksums; the earlier [VTU-only receipt](evidence/ceps-br77-slab-export.json)
is historical. This establishes Heart-side mesh export and import only; no CEPS
configuration, simulator run or cross-solver agreement is claimed.

## Heart-side traces

The [Heart trace fixture](br77-slab-traces-plan.md#observed-heart-side-results)
records 27 common-point voltage and cell-state trajectories, all-node
activation and the projected stimulus for two mesh resolutions. A strict
numeric comparison utility accepts an externally normalized CSV, but does not
verify the other solver's provenance or physical setup. No CEPS traces have
been obtained or compared.
The same two Heart meshes also passed the predeclared [two-time-step comparison](br77-slab-traces-plan.md#observed-temporal-refinement-results),
which characterizes this fixture but provides no independent solver evidence.

The subsequently inspected 25.07.04 source shows that selecting a cell attribute propagates it to incident vertices; full-amplitude nodal stimulation would not reproduce Heart's volume-projected source at the region boundary. A [new candidate point-attribute mapping](ceps-stimulus-mapping-plan.md#observed-source-review-and-preparation) corrects the sign and matches the projected nodal fractions arithmetically on four exported meshes. CEPS itself has not read or run those files.

A [complete candidate configuration and strict probe normalizer](ceps-br77-run-package-plan.md) are available for refinements 2 and 4 at two time steps. The normalizer has only been tested on fabricated writer-shaped data, and the configuration has not been run in CEPS.

## Work required for a meaningful comparison

- Build and execute the now [hash-pinned CEPS source archive](ceps-stimulus-mapping-plan.md#observed-source-review-and-preparation), then capture its reported build
  and numerical options. The documentation changes over time; it is not a
  pinned executable. This host did not expose `ceps`, `openCARP`, `mpiexec`,
  Docker, Podman or a PETSc pkg-config entry on the checked paths. CEPS's
  [installation instructions](https://carmen.gitlabpages.inria.fr/ceps/install.html)
  list MPI, PETSc, PTScotch and VTK or an official Docker image.
- Import the exported tetrahedral mesh in a pinned CEPS build, then verify
  its extents, labels, any reordered vertices, anisotropy orientation and
  probe coordinates. Match
  initial states, threshold, exact rectangular time interval and spatial
  stimulus projection, including the nodal support variation recorded in the
  Heart refinement protocol. CEPS documents that [cell attributes propagate
  to vertices](https://carmen.gitlabpages.inria.fr/ceps/inputsOutputs.html#attributes),
  so a cell-tagged region must not be assumed to produce Heart's projected
  load without inspecting the assembled source. Confirm that the CEPS input sign and units yield
  depolarization in a single-cell control before running the slab.
- Account for Heart's explicit Euler/mass-lumped method versus CEPS's selected
  time integrator and finite-element mass treatment. Use separate time/mesh
  refinement and a fixed or otherwise consistently represented stimulus;
  compare the same nodal traces and activation times with predeclared error
  and conservation checks. Record failures and source/output hashes.

CEPS's documented monodomain and BR77 support make it a
plausible external cross-check. They do not establish that CEPS reproduces
Heart's specific setup, prove that either result is physiologically accurate,
or make this project suitable for medical decisions.
