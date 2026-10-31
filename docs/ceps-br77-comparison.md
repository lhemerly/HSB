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
| Stimulus | inward +0.5 µA/mm² on the selected nodes | mathematical `I_app = -50` µA/cm² while active, according to the sign in the documented PDE; confirm actual input convention before executing |
| Geometry | 0.006 x 0.001 x 0.001 m | 0.6 x 0.1 x 0.1 cm, with stimulus region x <= 0.15 cm |
| Activation | first upward crossing of -40 mV | matching -40 mV crossing; verify CEPS tracking semantics |

For this selection, `D[m²/s] = 0.1 * sigma_i[mS/cm] /
((1+lambda) A_m[cm⁻¹] C_m[µF/cm²])`. The 0.1 factor combines
mS/µF = 1000 s⁻¹ and cm² = 1e-4 m². For example, `0.1 * 2.3 / (2 *
1000 * 1) = 1.15e-4 m²/s`. This algebra does not prove CEPS interprets an
input file or stimulus sign as assumed.

## Work required for a meaningful comparison

- Pin a CEPS source revision or container digest and capture its reported build
  and numerical options. The documentation changes over time; it is not a
  pinned executable. This host did not expose `ceps`, `openCARP`, `mpiexec`,
  Docker, Podman or a PETSc pkg-config entry on the checked paths. CEPS's
  [installation instructions](https://carmen.gitlabpages.inria.fr/ceps/install.html)
  list MPI, PETSc, PTScotch and VTK or an official Docker image.
- Export the *same tetrahedral mesh and vertex ordering*. CEPS documents
  centimeter coordinates and optional geometry scaling, so a mesh written in
  meters would need scale 100; verify the actual imported extents, labels,
  anisotropy orientation and probe coordinates. Match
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
