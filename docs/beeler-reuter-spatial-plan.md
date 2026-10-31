# Beeler–Reuter slab spatial-refinement protocol

This protocol follows the [synthetic tissue experiment](beeler-reuter-tissue-plan.md)
with the same 6 x 1 x 1 mm domain, ionic cell model, effective diffusion,
initial conditions, 0.5 µA/mm² stimulus on x <= 1.5 mm through 1 ms, and
-40 mV activation threshold. It is a space-refinement study, not a
patient-specific or independent-solver benchmark.

Before observing results, use cubic cell sizes 0.5, 0.25 and 0.125 mm with
six tetrahedra per cube, holding the time step at 0.0005 ms and stopping at
20 ms. Thus each run takes 40,000 steps. Keep the same nodal stimulus rule;
its discrete support varies with mesh size because the finite-element
interpolant has nonzero support beyond the last stimulated node. That is a
known part of this convergence experiment, not an exactly mesh-independent
stimulus integral.

At x=0 and x=6 mm, require every face vertex to activate by 20 ms. Compute
face mean activation using tensor-product trapezoidal weights, so edge and
corner weights are consistent with the same geometric face under refinement.
Also report activation at the same nine physical locations on each face:
y,z in {0, 0.5, 1} mm. Prespecify all of these acceptance checks:

- The medium-to-fine difference in weighted face means must be smaller than
  the coarse-to-medium difference at both faces.
- The medium-to-fine maximum absolute change at the nine common far-face
  points must be <= 0.5 ms; on the near face it must be <= 0.1 ms.
- Both far-face means must be at least 2 ms later than their corresponding
  near-face mean at every resolution.

Use the same explicit per-step work bounds and diffusion stability check.
Log each resolution's weighted means and common-point activation values as
soon as it completes. If the run fails, is interrupted, or a gate fails, retain
and report the observation without changing the prespecified gates. As only a
single time step is used and nodal stimulus projection changes, even a pass
is not proof of continuum accuracy, physiological conduction speed, patient
validity, or agreement with an external cardiac suite.

## Initial result and predeclared projection follow-up

The original experiment **failed** its far-face common-point check on Rust
1.95. The largest medium-to-fine point change was `0.516254 ms`, above the
predeclared `0.500000 ms` limit. The weighted face means, in ms, were:

| Cell size | Near face | Far face |
| --- | ---: | ---: |
| 0.5 mm | 0.810408 | 11.928874 |
| 0.25 mm | 0.810327 | 10.206477 |
| 0.125 mm | 0.810304 | 9.752562 |

The medium-to-fine face-mean changes did decrease and both face delays exceeded
2 ms, but these facts do not override the failed point gate. The original
failure is retained as a separate ignored diagnostic test and in the
[checkpoint receipt](evidence/beeler-reuter-spatial.json), which binds the earlier tested source.
The recorded [nodal observations](evidence/beeler-reuter-spatial-nodal-observation.log)
and [projected observations](evidence/beeler-reuter-spatial-projected-observation.log)
retain the numerical result and failure lines from those runs.

Before running a distinct follow-up, hold the physical stimulated region
fixed as a cellwise constant field on the same aligned meshes. Compute each
nodal source by volume-weighted mass-lumped projection. The piecewise
constant region occupies exactly 1.5 x 1 x 1 mm³ for every mesh. Verify that
the integrated projected source agrees with the integrated cell source to
relative error <= 1e-12, and with the analytic region volume and stimulus to
relative error <= 1e-12. Repeat all the original face gates unchanged on the
three meshes and print all face values. Treat this as a new experiment; it
cannot turn the original failure into a pass. A different result would not by
itself prove that stimulus projection caused the original discrepancy, nor
establish a continuum reference or clinical validity.

## Projection follow-up result and finer-grid protocol

The projected-source experiment **also failed** the unchanged far-face
common-point gate: its largest medium-to-fine change was `0.662216 ms`, above
`0.500000 ms`. The cell and nodal stimulus integrals passed the declared
conservation checks on all three meshes. Weighted far-face mean activation
was `12.585668`, `10.495831` and `9.880214 ms` for cell sizes 0.5, 0.25 and
0.125 mm, respectively. The decrease in adjacent differences did not satisfy
the pointwise acceptance gate; the projection alone did not resolve this
mesh sensitivity. Neither experiment establishes its cause.

Before a further run, use the same projected-source protocol, same time step,
and the next three cell sizes: 0.25, 0.125 and 0.0625 mm. Apply **the same**
predeclared volume conservation, weighted-mean contraction, far-face
0.5 ms and near-face 0.1 ms common-point gates. Keep both earlier failures
intact. This finer three-mesh experiment is separate: even if it passes, it
will only show the stated convergence indicators for those resolutions and
this stimulus, not provide independent physical or clinical validation.

## Finer projected-source result

The finer experiment, compiled from commit
`5fb47291c1275bc1025e7090dd4a7d6f58b00965`, **passed** its predeclared
checks on Rust 1.95. Weighted near/far face means were `0.810473/10.495831`,
`0.810340/9.880214`, and `0.810314/9.745270 ms` at cell sizes 0.25, 0.125
and 0.0625 mm. The far-face mean changes contracted from `0.615617` to
`0.134944 ms`; the maximum change at the nine common far-face points was
`0.159844 ms`, below the `0.500000 ms` gate. The source-integral checks and
near-face gate also passed. An [independent log audit](evidence/beeler-reuter-spatial-finer.json)
recomputed these gates from the [recorded observation lines](evidence/beeler-reuter-spatial-finer-observation.log);
it did not independently reconstruct the underlying fields. The observation
files retain selected result lines and omit build and local-path output.

This finer result does not erase the two earlier failures or prove general
spatial convergence. It uses a single time step, one artificial geometry,
and an historical cell model; external-solver and clinical validation remain
open. Run individual diagnostics with:

```sh
cargo test -p hemo-electrophysiology --release --test beeler_reuter_tissue paced_slab_spatial_refinement --locked -- --ignored --exact --nocapture
cargo test -p hemo-electrophysiology --release --test beeler_reuter_tissue paced_slab_spatial_refinement_projected --locked -- --ignored --exact --nocapture
cargo test -p hemo-electrophysiology --release --test beeler_reuter_tissue paced_slab_spatial_refinement_projected_finer --locked -- --ignored --exact --nocapture
```

The first two commands are expected to report the recorded failed gates at
the current implementation; the third produced the passing finer result. The bounded
`beeler_reuter_tissue::Model::project_cell_stimulus` utility projects one
piecewise-constant source per tetrahedron into a nodal source using the same
lumped volumes as diffusion. Its discrete volume integral is preserved to
floating-point precision; choosing cell values for regions that cut through
elements remains the caller's responsibility.
