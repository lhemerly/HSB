# Pressure on a supplied region interface

The anatomy importer now retains numeric neighboring-region provenance from a
multi-region labelmap. Native model preparation can select one of those interfaces
for pressure loading. This connects an explicitly supplied wall/blood-pool
segmentation to the existing Rust/native mechanics workflow. Region numbers
carry caller-defined meaning; the code assigns no anatomical names.

## Import and model setup

Import the selected wall label through the existing [anatomy API](exam-anatomy-api.md).
For example, a supplied labelmap can use wall label `1`, blood-pool label `2` and
exterior label `0`. The selected wall mask, vertices and triangles are unchanged.
When the cropped neighborhood contains another nonzero label, its report adds
`surface_interfaces`, and the API summary exposes neighboring labels, triangle
counts, areas and unclassified coverage. Binary-only imports retain their
existing report behavior; older stored records have no interface metadata.
Reimport a multi-region source to produce a new revision. Existing model
snapshots stay unchanged.

Classification follows the exact marching-tetrahedron provenance: a triangle
gets an adjacent label only when every exterior sample in its generating
tetrahedron has that same original numeric label. Mixed exterior labels and
artificial padding remain unclassified. There is no closest-region assignment,
surface repair, coordinate change or invented boundary label.

The report schema is `heart-labelmap-surface-interfaces-v1`. Groups store
zero-based half-open triangle ranges `[start,end)` in `surface.vtp` polygon order,
with count and area summaries. These groups and the unclassified ranges partition
the exact surface. Native preparation checks the partition, rejects duplicate,
overlapping or out-of-range entries, and maps selected facets to the supplied
volume through exact original-coordinate correspondence and verified oriented
facet subdivisions. Every admitted descendant of a selected source facet receives
the same boundary selection; a geometry change or unverified partition rejects.
Reports supplied directly to the CLI remain caller assertions; the exam API
generates and snapshots them from owned source data.

Use an explicit setup boundary selection such as:

```json
{
  "selection": {"type":"surface_interface","adjacent_label":2},
  "condition": {"type":"normal_traction","outward_pa":-1}
}
```

On a wall surface facing the supplied blood pool, positive cavity pressure acts
opposite the wall's outward normal, hence `outward_pa=-pressure_pa`. Supply fixed
supports separately. Unselected, unconstrained facets have the native solver's
natural zero-traction condition. Missing/entirely unclassified interfaces reject;
there is no fallback to all remaining surfaces. Load/support overlaps also reject.

The workbench pressure form now offers **Imported region interface**, asks for
the neighboring numeric label, and displays retained interface counts. It emits
the same selector and pressure sign as the setup file. Its plane form supports
LPS coordinate-axis planes; use an explicit setup file for an oblique acquisition
plane or more complex supports. Build/configure the updated `hemo-sim` with the
API; older native runners reject the new selector. Runtime preparation stays Rust.

## Public human MRI check

The [Sunnybrook SC-N-03 case](sunnybrook-human-anatomy.md) now retains its expert
inner-contour fill as label `2`, alongside the same 4,451 wall voxels in label `1`.
All 8,541 blood-pool voxels and the wall match an independent ray-crossing raster
audit under the declared pixel/edge convention. The wall surface and existing
33,349-vertex/117,008-tetrahedron mesh remain byte-identical to the earlier case.

The source surface has 31,678 triangles adjacent to region `0`, 20,640 adjacent
to region `2`, and 3,782 unclassified. Unclassified area is 14.93% of the total;
that uncertainty remains explicit and needs review before physiological use.

The declared control uses the same arbitrary `E=100 kPa`, `nu=0.3` and fixed
acquisition-plane end cap, with a positive **1 Pa unit pressure only on region-2
facets**. The outer and unclassified surfaces are otherwise unloaded. This is
an incremental load-pattern control; it does not recover an unloaded reference,
calibrate tissue or represent full physiological inflation. Maximum element
strain is already about 0.47% at this unit load; extrapolation to larger pressures
requires a justified model and further validation.

Both the standalone native run and actual owned API workflow complete using
unmodified svMultiPhysics/PETSc ILU. Their result files are byte-identical and
pass unchanged independent force, reaction, energy/work, constraint, small-strain,
positive-deformation and pseudo-step checks. The API also passes caller-fixture
attestation, immutable interface/timing snapshots, private artifact hashes and
restart recovery. Independent anatomical/medical review remains open.

An independent XML/coordinate-set audit confirms all 20,640 loaded facets and
the pressure sign, with zero unclassified facets loaded. A counterfactual that
applies the same inward pressure to every remaining face is rejected by that
audit. The [aggregate receipt](evidence/label-interface-pressure.json) records
these checks without publishing source coordinates or meshes. Workbench/report
DOM and data checks pass; browser/network and GPU execution remain unverified.

The existing development contour helper adds `--blood-pool-label 2` to retain
the paired manual inner region. The [human-case recipe](sunnybrook-human-anatomy.md)
supplies its remaining flags. Independent facet binding can be checked with:

```sh
python3 scripts/audit_label_interface_case.py \
  --report /private/anatomy/anatomy.json --surface /private/anatomy/surface.vtp \
  --mesh /private/exact-mesh.vtu --case /private/prepared/case.json \
  --adjacent-label 2 --pressure-pa 1 --output /private/new-binding-check.json
```

Use new private output destinations. The additional public API tests are
`public_expert_wall_blood_interfaces_preserve_surface_and_timing` and
`native_public_human_cine_interface_pressure_api`, using the human-case test
environment variables and the paired-label mask/interface setup. They pin
dataset-specific hashes and remain ignored unless those inputs are supplied.


Large interface areas now use compensated Float64 summation for each group,
unclassified facets and the total. This avoids accumulation drift in summaries
with hundreds of thousands of facets. It does not change vertices, triangles,
classification rules or pressure selection. In the
[corrected CT API control](evidence/automatic-ct-native-api.json), the independent
exact-interface audit and its original `1e-12` relative area gate pass. Older
reports retain their original values and failed diagnostics.
