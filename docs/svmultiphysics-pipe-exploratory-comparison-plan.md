# Exploratory field comparison for the failed five-step pipe run

The pinned svMultiPhysics `pipe_3d` input specifies five steps of `0.0001`, and its stored reference is named `result_005`; it has no `TimeValue` metadata, so the reference time `0.0005` is inferred from the input and filename. The archived Heart solver wrote a five-step trace at that time, but its independent five-step sequence audit failed at step two and its fifth step failed the separate weak continuity gate. The original independent results remain failed. This retrospective diagnostic records the size and spatial distribution of field differences; it does not introduce a scientific pass criterion or turn the Heart trace into an accepted solution.

Before calculating field differences, use the pinned reference node map, the exact converted mesh hashes and the original fifth Heart trace. Confirm its trace identity against the fifth-step continuity audit and retain the failed audit and original sequence failure. Use the existing comparison tool with source length, mass and time scales all equal to 1, exactly as in the Heart run; these are dimensionless matching assumptions, not verified physical units. Report unweighted original-node RMS and maximum fluid velocity, raw and mean-offset-adjusted pressure, and solid-displacement differences. Include a record that upstream uses a hexahedral monolithic FSI model whereas the Heart trace uses a tetrahedral partitioned Stokes FSI model, with different mesh motion, boundary handling and time methods. The original upstream output is a stored regression reference, not an svMultiPhysics execution in this workspace.

Any numbers conflate these model, discretization and unit uncertainties as well as the known Heart audit failures. Do not interpret a small difference as validation, infer root causes from a large difference, or claim clinical relevance. Preserve the pinned reference and the historical failures unchanged. This is not the pending matched accepted cross-solver comparison.

## Observed diagnostic

The fifth Heart step's continuity audit failed 2,034 of 8,509 rows; the separate sequence audit failed at step two. Using the explicitly assumed numerical scale 1, the unweighted node RMS differences relative to each stored reference's RMS were **35.8% for fluid velocity**, **8.01% for raw fluid pressure**, and **18.5% for solid displacement**. The pressure mean-offset-adjusted RMS ratio was 7.78%, with a different shifted reference denominator; this adjustment is reported separately and does not assert that the mean pressure difference is harmless. The [diagnostic receipt](evidence/svmultiphysics-pipe-exploratory-comparison.json) records raw and maximum values, field and audit hashes, the failed status and the limitations.

These values are **not error estimates against a matched solution**. Different meshes, fluid and mesh-motion equations, boundary conditions and time methods, unknown physical units, unverified reference time metadata and the known failed Heart audit all confound interpretation. The stored reference comes from upstream; no new external solver run occurred. This diagnostic shows why a matched accepted comparison is still required; it cannot identify which discrepancy matters most.

To reproduce from the retained local artifacts, use a new report path:

```sh
python3 scripts/test_diagnose_svmultiphysics_pipe_failed.py
python3 scripts/diagnose_svmultiphysics_pipe_failed.py \
  /private/path/reference-nodes.json /private/path/fluid.vtu /private/path/solid.vtu \
  /private/path/sequence/step-005.json /private/path/step-005-continuity-audit.json \
  docs/evidence/svmultiphysics-pipe-sequence-step-005-result.json \
  docs/evidence/svmultiphysics-pipe-sequence-completed-result.json \
  /private/path/new-diagnostic.json
```

The wrapper requires a failed continuity audit and matching trace, mesh, step and sequence evidence, and marks its output `not_accepted`. It uses the existing [guarded comparator](svmultiphysics-pipe-comparison.md), whose synthetic guard tests were rerun. Hashes establish file consistency, not authenticity or scientific validity.
