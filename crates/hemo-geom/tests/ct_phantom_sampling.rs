use hemo_geom::{
    Point3, Vector3,
    cross_section::{SectionOptions, measure},
    segmentation::{
        Connectivity, GridGeometry, IsoOptions, MarchingTetrahedra, ScalarGrid, SeededThreshold,
        SurfaceExtractor, ThresholdOptions, VolumeSegmenter,
    },
};

#[test]
fn tilted_quantized_phantom_sampling_and_independent_pixel_count() {
    let expected_unrounded = std::f64::consts::PI * 0.003 * 0.0015 * 0.75;
    let expected_rounded = std::f64::consts::PI * 0.003 * 0.0015 * 0.755;
    let mut rms_squared = [0.; 2];
    let mut centered = [0.; 2];
    for (resolution, intervals) in [20usize, 80].into_iter().enumerate() {
        let n = intervals + 1;
        let mid = intervals / 2;
        let h = 0.01 / intervals as f64;
        let axes = [
            Vector3::new(h, 0., 0.),
            Vector3::new(0., h, 0.),
            Vector3::new(0.0001, 0., 0.0005),
        ];
        let geometry = GridGeometry::new([n, n, 13], Point3::new(0.005, 0.006, 0.), axes).unwrap();
        for sx in [-0.25_f64, 0., 0.25] {
            for sy in [-0.25_f64, 0., 0.25] {
                let dx = sx * h;
                let dy = sy * h;
                let intensity = |x: usize, y: usize| {
                    let x = (x as f64 - mid as f64) * h - dx;
                    let y = (y as f64 - mid as f64) * h - dy;
                    300. - 100. * ((x / 0.003).powi(2) + (y / 0.0015).powi(2))
                };
                let mut voxels = Vec::with_capacity(n * n * 13);
                for _ in 0..13 {
                    for y in 0..n {
                        for x in 0..n {
                            voxels.push(intensity(x, y).round() as i16 as f32);
                        }
                    }
                }
                // Count directly from the unrounded inequality, independent of
                // seeded region growth and marching-tetrahedra triangulation.
                let count = (0..n)
                    .flat_map(|y| (0..n).map(move |x| (x, y)))
                    .filter(|&(x, y)| intensity(x, y) >= 224.5)
                    .count();
                let grid = ScalarGrid::new(geometry, &voxels).unwrap();
                let mask = SeededThreshold
                    .segment(
                        grid,
                        &ThresholdOptions {
                            lower: 225.,
                            upper: 1000.,
                            seeds: vec![[mid, mid, 6]],
                            connectivity: Connectivity::Faces6,
                            max_selected_voxels: n * n * 13,
                        },
                    )
                    .unwrap();
                assert_eq!(mask.selected_voxels(), count * 13);
                let surface = MarchingTetrahedra
                    .extract(mask.grid(), IsoOptions::default())
                    .unwrap();
                assert!(surface.is_closed());
                let seed = geometry.voxel_position([mid, mid, 0]).unwrap()
                    + axes[2] * 5.66
                    + Vector3::new(dx, dy, 0.);
                let section =
                    measure(&surface, seed, Vector3::z(), SectionOptions::default()).unwrap();
                assert_eq!(section.contour_count, 1);
                assert!((section.area_m2 - count as f64 * h * h).abs() <= h * h + 1e-18);
                if sx == 0. && sy == 0. {
                    centered[resolution] = section.area_m2;
                }
                let error = section.area_m2 - expected_rounded;
                rms_squared[resolution] += error * error / 9.;
                println!(
                    "h_mm={:.3} offset=({sx:.2},{sy:.2}) count={count} area_m2={:.17e} delta_rounded_m2={:.17e} delta_unrounded_m2={:.17e}",
                    h * 1000.,
                    section.area_m2,
                    error,
                    section.area_m2 - expected_unrounded
                );
            }
        }
    }
    assert!((centered[0] - 1.0687499999999989e-5).abs() < 1e-16);
    assert!((centered[1] - 1.0699218749999992e-5).abs() < 1e-16);
    let rms = rms_squared.map(f64::sqrt);
    println!(
        "rounded threshold area_m2={expected_rounded:.17e}; unrounded area_m2={expected_unrounded:.17e}; rms_m2={rms:?}"
    );
    assert!(rms[1] < rms[0]);
}
