# Synthetic CT to 1D network: image and segmentation sensitivity

Connect existing native components end to end on a synthetic tilted CT phantom: Part 10 decoding, physical affine, caller-seeded intensity threshold, marching-tetrahedra surface, caller-selected cross-section, opt-in 1D reference area, and a short prescribed-flow/RCR run. This is an integration benchmark rather than a new automated patient pipeline. The caller supplies the centerline, plane, material, fluid, reference pressure and boundary conditions; none is inferred clinically.

Construct an elliptical intensity field on three square in-plane grids (0.5, 0.25 and 0.125 mm) with 0.5 mm slice spacing and regular 0.1 mm in-plane shift per slice. All images cover 10 by 10 mm across 13 slices. At each voxel center, intensities are the nearest integer to `300 - 100*((x/3 mm)^2 + (y/1.5 mm)^2)`, with the origin at the ellipse center and intensities in the signed CT pixel domain. Use thresholds 200 and 225 through 1000, 6-connectivity and a central seed. Their continuous, unrounded ideal areas are respectively `pi*3*1.5 mm²` and 75% of that area. Use a horizontal world-space plane at 2.83 mm (deliberately away from voxel-derived section vertices). Use a straight tilted centerline whose midpoint is the plane seed and whose length is less than the default 5 mm maximum segment length. Hold explicitly prescribed wall and flow/RCR conditions fixed. The plane is horizontal, not perpendicular to the tilted centerline.

Before running, require each extracted closed surface and one-contour section to be accepted; each 1D tube must carry exactly the measured section area and caller-provided plane/source record. Require the fine-grid areas to be within 8% of their ideal continuous values and to have smaller absolute error than the coarse areas. Require the higher threshold to decrease measured area on every grid. Advance the fine-grid models for the same 5 ms synthetic pulse, require finite results, positive inlet flow and a volume-balance error below `1e-13 m³`; compare the area and final inlet pressure as a descriptive sensitivity result, not a physiological uncertainty estimate. Reject a segmentation seed outside the accepted intensity range without building a network. Test that repeated stack orders agree on the same physical grid/section. No patient images or identifiers are involved.

The continuous phantom uses idealized smooth intensity, integer quantization and binary thresholding; it is not an independent scanner, reconstruction, segmentation, blood-flow or clinical ground truth. Axis geometry and lengths are explicit numerical fixture assumptions. Real acquisition uncertainty, multiphase registration, segmentation choices, centerline/plane choices, prestress, parameters, durable private provenance, physiological measurements and clinical validation remain open. REST/MCP default assembly remains unchanged.

## Observed result and retained failure

The synthetic DICOM-to-1D path completed at both thresholds on all three grids. Reversing the input slices produced identical affine and voxel values. The selected section reached the 1D tube with its plane and caller-supplied label, and the fine-grid synthetic runs met the declared volume-balance and finite-flow checks. A rejected outside seed did not produce a model.

| In-plane spacing | Area at threshold 200 | Area at threshold 225 |
| --- | ---: | ---: |
| 0.5 mm | 13.6875 mm² | 10.6875 mm² |
| 0.25 mm | 13.796875 mm² | 10.671875 mm² |
| 0.125 mm | 14.01171875 mm² | 10.69921875 mm² |
| Continuous ideal before integer rounding | 14.13716694 mm² | 10.60287521 mm² |

The fine-grid areas were within 8% of the declared ideals and were lower at the higher threshold. The preregistered finer-versus-coarser improvement gate **failed** for threshold 225: absolute error increased from about `0.0846 mm²` to `0.0963 mm²`. The threshold-200 error decreased. Integer quantization and sampling can contribute, but these three spacings do not establish their relative causes or convergence. The failed gate is retained as an ignored-by-default test; run it explicitly with `cargo test -p hemo-io --test dicom synthetic_ct_segmentation_refinement_gate --locked -- --ignored --nocapture` to reproduce the failure. The normal integration test does not claim this gate passed.

On this one fine-grid fixture, changing the threshold reduced area by about 23.64% and changed the 5 ms inlet pressure from 10059.79 Pa to 10073.75 Pa. These are synthetic model outputs under fixed invented conditions, not an uncertainty distribution or evidence about patients. The source, plan and logs are identified in the [receipt](evidence/ct-to-1d-phantom.json).

A separate [grid-offset and quantization follow-up](ct-phantom-grid-offset-plan.md) compares nine alignments with an independent 2D count. Its aggregate RMS improves at finer spacing, but the original single-alignment gate remains failed.
