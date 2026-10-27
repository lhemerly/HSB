mod support;
use hemo_core::uom::si::{dynamic_viscosity::pascal_second, pressure::pascal, time::second};
use hemo_core::{DynamicViscosity, Error, Pressure, Time, blood::ViscosityModel};
use hemo_fields::{FieldLimits, VolumeFields};
use hemo_geom::{Point3, Vector3, volume::TetrahedralMesh};
use support::*;
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} != {b}, tolerance {tol}");
}

#[test]
fn affine_fields_recover_gradients_flux_and_supplied_pressure() {
    let mesh = grid(3);
    let g = [[1., 2., 3.], [-4., 5., 6.], [7., 8., -9.]];
    let velocity = velocity(&mesh, |p| {
        std::array::from_fn(|i| 0.3 + (0..3).map(|j| g[i][j] * p[j]).sum::<f64>())
    });
    let pressure: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| Pressure::new::<pascal>(123. + 20. * p.x))
        .collect();
    let result = VolumeFields::evaluate(
        &mesh,
        &velocity,
        Some(&pressure),
        blood(),
        Default::default(),
        || false,
    )
    .unwrap();
    for cell in result.cells() {
        for (i, row) in g.iter().enumerate() {
            for (j, &expected) in row.iter().enumerate() {
                close(cell.velocity_gradient_per_second[i][j], expected, 1e-12);
            }
        }
        close(cell.divergence_per_second, -3., 1e-12);
    }
    let d = result.diagnostics();
    close(d.volume_m3, 0.02 * 0.004 * 0.004, 1e-20);
    close(d.net_outward_flow_m3_s, -3. * d.volume_m3, 1e-19);
    close(d.divergence_theorem_residual_m3_s, 0., 1e-19);
    for (face, field) in mesh.boundary_faces().iter().zip(result.boundary()) {
        let x = face
            .vertices()
            .map(|i| mesh.vertices_m()[i as usize].x)
            .iter()
            .sum::<f64>()
            / 3.;
        close(field.centroid_pressure_pa.unwrap(), 123. + 20. * x, 1e-12);
        let pressure_on_face = field.vertex_pressure_pa.unwrap();
        for (i, vertex) in face.vertices().iter().enumerate() {
            close(pressure_on_face[i], pressure[*vertex as usize].value, 0.);
        }
    }
}

#[test]
fn couette_wall_sign_and_large_pressure_invariance_are_explicit() {
    let mesh = grid(2);
    let u = velocity(&mesh, |p| [500. * p.y, 0., 0.]);
    let p = vec![Pressure::new::<pascal>(1e300); u.len()];
    let a = VolumeFields::evaluate(&mesh, &u, None, blood(), Default::default(), || false).unwrap();
    let b =
        VolumeFields::evaluate(&mesh, &u, Some(&p), blood(), Default::default(), || false).unwrap();
    let ids = walls(&mesh);
    let patch = a.wall_patch(&ids).unwrap();
    assert!(std::ptr::eq(patch.mesh(), &mesh));
    for face in patch.faces() {
        let i = face.boundary_face as usize;
        let n = mesh.boundary_faces()[i].outward_normal();
        close(face.wall_shear_pa[0], -2. * n[1], 1e-12);
        close(face.wall_shear_pa[1], 0., 1e-12);
        assert_eq!(
            a.boundary()[i].fluid_on_exterior_tangential_traction_pa,
            b.boundary()[i].fluid_on_exterior_tangential_traction_pa
        );
    }
    assert!(a.wall_patch(&[]).is_err());
    assert!(a.wall_patch(&[ids[0], ids[0]]).is_err());
    assert!(a.wall_patch(&[u32::MAX]).is_err());
}

#[test]
fn rigid_rotation_has_zero_strain_shear_and_divergence() {
    let mesh = grid(3);
    let u = velocity(&mesh, |p| {
        [
            3. * p.z - 2. * p.y,
            2. * p.x - 4. * p.z,
            4. * p.y - 3. * p.x,
        ]
    });
    let fields =
        VolumeFields::evaluate(&mesh, &u, None, blood(), Default::default(), || false).unwrap();
    for c in fields.cells() {
        close(c.shear_rate_per_second, 0., 1e-12);
        close(c.divergence_per_second, 0., 1e-12);
    }
    for f in fields.boundary() {
        for v in f.fluid_on_exterior_tangential_traction_pa {
            close(v, 0., 1e-14);
        }
    }
}

#[test]
fn generalized_newtonian_viscosity_uses_the_full_symmetric_strain_invariant() {
    let mesh = grid(2);
    let rate = 500.;
    let u = velocity(&mesh, |p| [rate * p.y, 0., 0.]);
    let model = ViscosityModel::CarreauYasuda {
        mu_zero: DynamicViscosity::new::<pascal_second>(0.056),
        mu_infinity: DynamicViscosity::new::<pascal_second>(0.0035),
        relaxation: Time::new::<second>(3.313),
        transition: 2.,
        power: 0.3568,
    };
    let result =
        VolumeFields::evaluate(&mesh, &u, None, model, Default::default(), || false).unwrap();
    let mu = 0.0035 + (0.056 - 0.0035) * (1. + (3.313 * rate).powi(2)).powf((0.3568 - 1.) / 2.);
    for c in result.cells() {
        close(c.shear_rate_per_second, rate, 1e-10);
        close(c.viscosity_pa_s, mu, 1e-15);
    }
    for f in result.wall_patch(&walls(&mesh)).unwrap().faces() {
        close(f.wall_shear_pa[0].abs(), mu * rate, 1e-12);
    }
}

#[test]
fn poiseuille_channel_refinement_converges_in_wall_shear_and_volume_flow() {
    let mut previous = None;
    for ny in [4, 8, 16, 32] {
        let mesh = grid(ny);
        let u = velocity(&mesh, |p| [0.25 * (1. - (p.y / 0.002).powi(2)), 0., 0.]);
        let result =
            VolumeFields::evaluate(&mesh, &u, None, blood(), Default::default(), || false).unwrap();
        let analytic_shear = 2. * 0.004 * 0.25 / 0.002;
        let analytic_flow = 4. / 3. * 0.25 * 0.002 * 0.004;
        let patch = result.wall_patch(&walls(&mesh)).unwrap();
        let mut shear_error = 0.0_f64;
        for f in patch.faces() {
            close(
                f.wall_shear_pa[0],
                analytic_shear * (1. - 1. / ny as f64),
                2e-12,
            );
            shear_error = shear_error.max((f.wall_shear_pa[0] - analytic_shear).abs());
        }
        let flow: f64 = mesh
            .boundary_faces()
            .iter()
            .zip(result.boundary())
            .filter(|(f, _)| f.outward_normal()[0] > 0.999)
            .map(|(_, v)| v.outward_flow_m3_s)
            .sum();
        let flow_error = (flow - analytic_flow).abs();
        close(
            result.diagnostics().divergence_theorem_residual_m3_s,
            0.,
            1e-20,
        );
        if let Some((s, q)) = previous {
            close(s / shear_error, 2., 1e-10);
            close(q / flow_error, 4., 1e-9);
        }
        previous = Some((shear_error, flow_error));
    }
}

#[test]
fn field_vectors_and_tractions_rotate_with_the_geometry() {
    let mesh = grid(2);
    let axis = Vector3::new(1., 2., 3.).normalize();
    let theta = 0.71_f64;
    let rotate = |v: Vector3<f64>| {
        v * theta.cos() + axis.cross(&v) * theta.sin() + axis * axis.dot(&v) * (1. - theta.cos())
    };
    let offset = Vector3::new(0.9, -1.7, 2.1);
    let rotated = TetrahedralMesh::new(
        mesh.vertices_m()
            .iter()
            .map(|p| Point3::from(rotate(p.coords) + offset))
            .collect(),
        mesh.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap();
    let u = velocity(&mesh, |p| [20. * p.y, 3. * p.z, -2. * p.x]);
    let ru: Vec<_> = u
        .iter()
        .map(|v| {
            let w = rotate(Vector3::new(v[0].value, v[1].value, v[2].value));
            [w.x, w.y, w.z]
                .map(hemo_core::Velocity::new::<hemo_core::uom::si::velocity::meter_per_second>)
        })
        .collect();
    let a = VolumeFields::evaluate(&mesh, &u, None, blood(), Default::default(), || false).unwrap();
    let b =
        VolumeFields::evaluate(&rotated, &ru, None, blood(), Default::default(), || false).unwrap();
    for (x, y) in a.boundary().iter().zip(b.boundary()) {
        let expected = rotate(Vector3::from(x.fluid_on_exterior_tangential_traction_pa));
        for i in 0..3 {
            close(
                expected[i],
                y.fluid_on_exterior_tangential_traction_pa[i],
                1e-11,
            );
        }
        close(x.outward_flow_m3_s, y.outward_flow_m3_s, 1e-17);
    }
}

#[test]
fn field_admission_limits_and_mid_operation_cancellation_fail_atomically() {
    let mesh = grid(2);
    let u = velocity(&mesh, |_| [1., 0., 0.]);
    assert!(
        VolumeFields::evaluate(&mesh, &u[..1], None, blood(), Default::default(), || false)
            .is_err()
    );
    assert!(
        VolumeFields::evaluate(&mesh, &u, Some(&[]), blood(), Default::default(), || false)
            .is_err()
    );
    let mut invalid = u.clone();
    invalid[0][0].value = f64::INFINITY;
    assert!(
        VolumeFields::evaluate(&mesh, &invalid, None, blood(), Default::default(), || false)
            .is_err()
    );
    for limits in [
        FieldLimits {
            maximum_cells: 0,
            ..Default::default()
        },
        FieldLimits {
            maximum_boundary_faces: 0,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            VolumeFields::evaluate(&mesh, &u, None, blood(), limits, || false),
            Err(Error::ResourceLimit(_))
        ));
    }
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        VolumeFields::evaluate(&mesh, &u, None, blood(), Default::default(), || {
            calls.set(calls.get() + 1);
            calls.get() == 3
        }),
        Err(Error::Cancelled)
    ));
}

#[test]
fn wall_time_metrics_preserve_nonuniform_windows_and_reversals() {
    let mesh = grid(2);
    let wall = walls(&mesh);
    for (times, amplitudes, tawss, osi) in [
        ([0., 0.1, 1.], [1., 3., 3.], 5.8, 0.),
        ([0., 0.5, 1.], [1., -1., 1.], 2., 0.5),
    ] {
        let frames: Vec<_> = amplitudes
            .iter()
            .map(|a| {
                VolumeFields::evaluate(
                    &mesh,
                    &velocity(&mesh, |p| [a * 500. * p.y, 0., 0.]),
                    None,
                    blood(),
                    Default::default(),
                    || false,
                )
                .unwrap()
            })
            .collect();
        let refs: Vec<_> = frames.iter().collect();
        let times = times.map(Time::new::<second>);
        let result =
            hemo_fields::wall_shear_metrics(&times, &refs, &wall, 1_000_000, || false).unwrap();
        assert!(std::ptr::eq(result.mesh(), &mesh));
        for f in result.faces() {
            close(f.metrics.time_averaged_wss_pa, tawss, 1e-12);
            close(f.metrics.oscillatory_shear_index.unwrap(), osi, 1e-12);
            close(
                f.metrics.peak_wss_pa,
                if osi == 0. { 6. } else { 2. },
                1e-12,
            );
        }
    }
    let zero = VolumeFields::evaluate(
        &mesh,
        &velocity(&mesh, |_| [0.; 3]),
        None,
        blood(),
        Default::default(),
        || false,
    )
    .unwrap();
    let t = [Time::new::<second>(0.), Time::new::<second>(1.)];
    let result =
        hemo_fields::wall_shear_metrics(&t, &[&zero, &zero], &wall, 1_000_000, || false).unwrap();
    assert!(
        result
            .faces()
            .iter()
            .all(|f| f.metrics.oscillatory_shear_index.is_none())
    );
}

#[test]
fn temporal_integration_rejects_different_meshes_bad_time_and_work_limits() {
    let a = grid(2);
    let b = grid(2);
    let fa = VolumeFields::evaluate(
        &a,
        &velocity(&a, |_| [0.; 3]),
        None,
        blood(),
        Default::default(),
        || false,
    )
    .unwrap();
    let fb = VolumeFields::evaluate(
        &b,
        &velocity(&b, |_| [0.; 3]),
        None,
        blood(),
        Default::default(),
        || false,
    )
    .unwrap();
    let t = [Time::new::<second>(0.), Time::new::<second>(1.)];
    let wall = walls(&a);
    assert!(hemo_fields::wall_shear_metrics(&t, &[&fa, &fb], &wall, 10000, || false).is_err());
    assert!(hemo_fields::wall_shear_metrics(&t[..1], &[&fa, &fa], &wall, 10000, || false).is_err());
    assert!(
        hemo_fields::wall_shear_metrics(&[t[0], t[0]], &[&fa, &fa], &wall, 10000, || false)
            .is_err()
    );
    assert!(matches!(
        hemo_fields::wall_shear_metrics(&t, &[&fa, &fa], &wall, 1, || false),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        hemo_fields::wall_shear_metrics(&t, &[&fa, &fa], &wall, 10000, || true),
        Err(Error::Cancelled)
    ));
}

#[test]
fn nonfinite_pressure_invalid_viscosity_and_gradient_overflow_are_rejected() {
    let mesh = grid(2);
    let mut u = velocity(&mesh, |_| [0.; 3]);
    let mut p = vec![Pressure::new::<pascal>(100.); u.len()];
    p[1].value = f64::NAN;
    assert!(
        VolumeFields::evaluate(&mesh, &u, Some(&p), blood(), Default::default(), || false).is_err()
    );
    let invalid = ViscosityModel::Newtonian {
        viscosity: DynamicViscosity::new::<pascal_second>(0.),
    };
    assert!(
        VolumeFields::evaluate(&mesh, &u, None, invalid, Default::default(), || false).is_err()
    );
    u[1][0].value = f64::MAX;
    assert!(matches!(
        VolumeFields::evaluate(&mesh, &u, None, blood(), Default::default(), || false),
        Err(Error::Numerical(_))
    ));
}

#[test]
fn temporal_cancellation_empty_selection_and_nonfinite_time_are_rejected() {
    let mesh = grid(2);
    let u = velocity(&mesh, |_| [0.; 3]);
    let f = VolumeFields::evaluate(&mesh, &u, None, blood(), Default::default(), || false).unwrap();
    let times = [Time::new::<second>(0.), Time::new::<second>(1.)];
    let wall = walls(&mesh);
    assert!(hemo_fields::wall_shear_metrics(&times, &[&f, &f], &[], 0, || false).is_err());
    assert!(
        hemo_fields::wall_shear_metrics(
            &[times[0], Time::new::<second>(f64::INFINITY)],
            &[&f, &f],
            &wall,
            10000,
            || false
        )
        .is_err()
    );
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        hemo_fields::wall_shear_metrics(&times, &[&f, &f], &wall, 10000, || {
            calls.set(calls.get() + 1);
            calls.get() == 2
        }),
        Err(Error::Cancelled)
    ));
}
