# Matching the BR77 slab stimulus to CEPS: source-informed preparation

The [candidate comparison](ceps-br77-comparison.md) has not run CEPS and its suggested stimulus sign and cell-attribute projection were unverified. Inspect a pinned upstream CEPS source archive before generating a candidate input. Check the ionic current sign and conversion, how VTK point and cell attributes reach P1 degrees of freedom, support selection, and source timing. Record the exact source revision/archive digest and the distinction between source reading and executed behavior.

On the four previously exported Heart slab meshes, independently reconstruct each nodal mass-lumped cell-source fraction as selected incident tetrahedron volume divided by total incident tetrahedron volume. Quantify the effect of the naive CEPS cell-attribute candidate, under the source-derived assumption that every vertex incident to a selected cell gets full stimulus. Compare mass-lumped integrals and nodal values against Heart's projected source; preserve discrepancies rather than using them as cross-solver results.

Create a separate candidate legacy VTK file containing integer point attributes for each distinct nonzero projected fraction and one CEPS volumetric stimulation per class. The candidate must use the source-derived positive current sign and matching amplitude, a single constant pulse on the half-open interval [0, 1) ms, and no label collisions with the existing cell attributes. Use exact rational fractions for these uniform tetrahedral fixtures and reject unexpected nonuniform cell volumes, malformed meshes, unexpected class counts, changed source labels or preexisting output. Audit every candidate point label and amplitude independently against geometric volume-weighted projection and require agreement to `1e-12`; require integrated source volume to match the physical 1.5e-9 m³ region to relative `1e-12`. Check the naive whole-node support produces a different source, and report all four resolutions. Retain source and artifact hashes. The intended source match is conditional on CEPS actually importing the attributes and using the selected mass treatment as read from source. No CEPS execution, physiological validation or clinical claim is implied.

## Observed source review and preparation

The [25.07.04 upstream archive](https://files.inria.fr/ceps/sources/ceps-25.07.04.tar.gz) has SHA-256 `3baedc3e3b3da7fc8aee9861cb7879bbc1294834c6282258daad21956fe3670a`. Its top-level directory is named `ceps-25.10`, while its `CMakeLists.txt` declares version `25.07.04`; the archive hash identifies the inspected source despite that naming inconsistency. No release signature was verified. Relevant source-file hashes and artifact hashes are in the [receipt](evidence/ceps-br77-stimulus-mapping.json).

- `BR77.cpp` computes `dtv = (negative ionic current + iStim) / cm`; `convertCurrentFromCepsUnit` divides its input by 100. Thus positive **50 µA/cm²** is the source-informed candidate for Heart's positive 0.5 µA/mm². The earlier -50 candidate was incorrect for CEPS's input convention. This is source analysis, not an observed depolarization run.
- `VtkMeshReader.cpp` reads integer point and cell scalars as attributes. `GeometryPartitioner.cpp` transfers cell attributes to incident nodes; `FiniteElements.cpp` constructs P1 degrees of freedom using node attributes; `SourceTermManager.cpp` restricts stimulus support by those attributes. A simple cell-label stimulus therefore selects boundary nodes at full amplitude, rather than Heart's fractional projected amplitudes. `CompactSupport.cpp` implements the constant pulse with `shift >= duration` excluded.
- CEPS's source supports an opt-in `numerics.use_mass_lumping`; matching it and the rest of its time integration to Heart still needs an actual run. The comparison must also verify import, node order, selected support, units, stimulus timing and the no-flux mesh treatment.

The new candidate assigns unique point attributes to the six nonzero projected fractions `1/4`, `1/3`, `1/2`, `2/3`, `3/4` and `1`. Its YAML fragment uses one positive stimulation per class. An independent volume-weighted audit checked every node and integrated source on all four meshes; maximum nodal fraction error was `3.89e-16`, and the integrated selected volume was `1.5e-9 m³`. Six guard tests passed, including altered amplitudes and labels with updated hashes.

For the original cell-label candidate, the source-derived full-node-support integral would exceed the intended projected integral by **16.67%, 8.33%, 4.17% and 2.08%** at cell sizes 0.5, 0.25, 0.125 and 0.0625 mm, respectively. These are calculations about the candidate setup, not CEPS simulation measurements. The environment denied an IPv4 socket and the earlier extracted OpenMPI initialization failed on socket creation; CEPS has not been built or executed here. The upstream archive's availability does not establish that the runtime can be used in this environment.

Reproduce after generating the original slab exports:

```sh
python3 scripts/prepare_ceps_br77_stimulus.py "$SLAB" "$NEW_OUTPUT_DIR"
python3 scripts/audit_ceps_br77_stimulus.py "$SLAB" "$NEW_OUTPUT_DIR"
python3 scripts/test_ceps_br77_stimulus.py "$SLAB"
```

The generated YAML is a stimulus fragment, not a complete or executed CEPS configuration. Patient, clinical and external-solver accuracy remain unverified.
