# HSB real-CT showcase

[Watch the 42-second film](media/hsb-real-ct-showcase.mp4)

A single original public DICOM series is the source for the full voxel anatomy, smoothed model, and connected pulmonary arterial simulation. The film shows a separate curved patch lift away from the artery for inspection, then fit the model. Its seated boundary is the surface used for the post-patch flow calculation. Both flow shots use the same test inflow and shared scales. The pulmonary trunk and both branches carry computed flow; the chambers provide anatomical context.

The research example uses steady flow and a hypothetical repair. Mesh and numerical checks support comparison on this case. Patient-specific cardiac-cycle response and clinical use require separate validation.

## Data and attribution

- Source: Narjes Benameur and coauthors, [3C: Cardiac-CT-Covid19](https://zenodo.org/records/10801492), CC BY 4.0, de-identified contrast-enhanced CT series. The film and cover are adaptations (cropping and windowing, automatic segmentation, mesh correction, virtual intervention, simulation and rendering), shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Anatomy segmentation used [TotalSegmentator](https://github.com/wasserth/TotalSegmentator/tree/951f07b9721404f5a4306236358d1d7cab1e3610) Task253. A research mesh edit and paired numerical solves supply the patch and flow visualizations.
