use hemo_core::Error;
use hemo_geom::{
    Point3,
    tetra_plane_split::{SplitOptions, split_cell},
    volume::TetrahedralMesh,
};

fn mesh(order: [u32; 4], shift: [f64; 3]) -> TetrahedralMesh {
    let coords = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    TetrahedralMesh::new(
        coords
            .into_iter()
            .map(|p| Point3::new(p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]))
            .collect(),
        vec![order],
        Default::default(),
        || false,
    )
    .unwrap()
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} != {b}, tolerance {tol}");
}

#[test]
fn one_versus_three_analytical_volume_and_linear_moments() {
    let m = mesh([0, 1, 2, 3], [0., 0., 0.]);
    let s = split_cell(
        &m,
        0,
        [0., 0., 0.25],
        [0., 0., 1.],
        Default::default(),
        || false,
    )
    .unwrap();
    let vol = 0.75_f64.powi(3) / 6.;
    close(s.positive.volume_m3, vol, 1e-14);
    close(s.negative.volume_m3, 1. / 6. - vol, 1e-14);
    for (actual, weight) in s
        .positive
        .p1_weights_m3
        .iter()
        .zip([0.1875, 0.1875, 0.1875, 0.4375])
    {
        close(*actual, vol * weight, 1e-14);
    }
    for i in 0..4 {
        close(
            s.positive.p1_weights_m3[i] + s.negative.p1_weights_m3[i],
            1. / 24.,
            1e-14,
        );
    }
    close(s.cap_area_m2, 0.75 * 0.75 / 2., 1e-14);
    assert_eq!(s.cap.len(), 3);
    let affine = [2., 4., 5., 7.];
    let integral: f64 = s
        .positive
        .p1_weights_m3
        .iter()
        .zip(affine)
        .map(|(w, x)| w * x)
        .sum();
    close(
        integral,
        vol * (2. + 2. * 0.1875 + 3. * 0.1875 + 5. * 0.4375),
        1e-14,
    );
    let reversed = split_cell(
        &m,
        0,
        [0., 0., 0.25],
        [0., 0., -1.],
        Default::default(),
        || false,
    )
    .unwrap();
    close(reversed.negative.volume_m3, s.positive.volume_m3, 1e-14);
    close(reversed.cap_area_m2, s.cap_area_m2, 1e-14);
    for i in 0..4 {
        close(
            reversed.negative.p1_weights_m3[i],
            s.positive.p1_weights_m3[i],
            1e-14,
        );
    }
}

#[test]
fn two_versus_two_analytical_moments_and_vertex_permutation() {
    let normal = [
        std::f64::consts::FRAC_1_SQRT_2,
        std::f64::consts::FRAC_1_SQRT_2,
        0.,
    ];
    let m = mesh([0, 1, 2, 3], [0., 0., 0.]);
    let s = split_cell(&m, 0, [0.5, 0., 0.], normal, Default::default(), || false).unwrap();
    close(s.positive.volume_m3, 1. / 12., 1e-14);
    close(s.negative.volume_m3, 1. / 12., 1e-14);
    assert_eq!(s.cap.len(), 4);
    for (actual, weight) in
        s.positive
            .p1_weights_m3
            .iter()
            .zip([5. / 32., 11. / 32., 11. / 32., 5. / 32.])
    {
        close(*actual, weight / 12., 1e-14);
    }
    let perm = [2, 0, 3, 1];
    let other = mesh(perm, [0., 0., 0.]);
    let t = split_cell(&other, 0, [0.5, 0., 0.], normal, Default::default(), || {
        false
    })
    .unwrap();
    for (i, &global) in perm.iter().enumerate() {
        close(
            t.positive.p1_weights_m3[i],
            s.positive.p1_weights_m3[global as usize],
            1e-14,
        );
    }
    let mut a = s.cap.iter().map(|x| x.edge).collect::<Vec<_>>();
    let mut b = t.cap.iter().map(|x| x.edge).collect::<Vec<_>>();
    a.sort();
    b.sort();
    assert_eq!(a, b);
}

#[test]
fn translation_and_input_guards() {
    let shift = [3., -2., 5.];
    let a = mesh([0, 1, 2, 3], [0., 0., 0.]);
    let b = mesh([0, 1, 2, 3], shift);
    let x = split_cell(
        &a,
        0,
        [0., 0., 0.25],
        [0., 0., 1.],
        Default::default(),
        || false,
    )
    .unwrap();
    let y = split_cell(
        &b,
        0,
        [3., -2., 5.25],
        [0., 0., 1.],
        Default::default(),
        || false,
    )
    .unwrap();
    close(x.positive.volume_m3, y.positive.volume_m3, 1e-14);
    assert!(
        split_cell(
            &a,
            0,
            [0., 0., 0.],
            [0., 0., 1.],
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        split_cell(
            &a,
            0,
            [0., 0., 2.],
            [0., 0., 1.],
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        split_cell(
            &a,
            10,
            [0., 0., 0.25],
            [0., 0., 1.],
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        split_cell(
            &a,
            0,
            [0., 0., 0.25],
            [0., 0., 2.],
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        split_cell(
            &a,
            0,
            [0., 0., 0.25],
            [0., 0., 1.],
            SplitOptions {
                plane_tolerance_m: f64::NAN,
                ..Default::default()
            },
            || false
        )
        .is_err()
    );
    assert!(matches!(
        split_cell(
            &a,
            0,
            [0., 0., 0.25],
            [0., 0., 1.],
            Default::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
}
