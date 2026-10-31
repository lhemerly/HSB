#![cfg(feature = "surface-traction")]
use hemo_core::Error;
use hemo_coupling::surface_overlap::{
    ChartPatch, CoplanarMortar, MortarOptions, ObjectiveMidpointForceLimits,
    ObjectiveMidpointOptions, ObjectiveMortar, ObjectiveOptions, ObjectiveSecantOptions,
    OverlapOptions, RigidCorrectionOptions,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};

fn height(x: f64, y: f64) -> f64 {
    0.01 * (x * x + y * y)
}
fn grid(n: usize, solid: bool) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                let a = x as f64 / n as f64;
                let b = y as f64 / n as f64;
                points.push(Point3::new(
                    a,
                    b,
                    height(a, b) + z as f64 / n as f64 - if solid { 1. } else { 0. },
                ));
            }
        }
    }
    let mut cells = Vec::new();
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                for order in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut p = [x, y, z];
                    let mut cell = [id(x, y, z); 4];
                    for (i, axis) in order.into_iter().enumerate() {
                        p[axis] += 1;
                        cell[i + 1] = id(p[0], p[1], p[2]);
                    }
                    cells.push(cell);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn faces(mesh: &TetrahedralMesh) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            f.vertices()
                .iter()
                .all(|&v| {
                    let p = mesh.vertices_m()[v as usize];
                    (p.z - height(p.x, p.y)).abs() < 1e-12
                })
                .then_some(i)
        })
        .collect()
}
fn uv(mesh: &TetrahedralMesh) -> Vec<[f64; 2]> {
    mesh.vertices_m().iter().map(|p| [p.x, p.y]).collect()
}
fn options(pair_checks: usize, gap: f64) -> OverlapOptions {
    OverlapOptions {
        distance_tolerance_m: gap,
        relative_area_tolerance: 1e-10,
        maximum_pair_checks: pair_checks,
    }
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn parameters() -> ObjectiveOptions {
    ObjectiveOptions {
        minimum_reference_span_m: 1e-6,
        minimum_current_edge_ratio: 0.01,
        maximum_current_edge_ratio: 10.,
        minimum_sine_angle: 0.01,
        maximum_relative_gap: 0.05,
    }
}
fn base<'a>(
    fluid: &'a TetrahedralMesh,
    solid: &'a TetrahedralMesh,
    ff: &[usize],
    sf: &[usize],
    fu: &[[f64; 2]],
    su: &[[f64; 2]],
) -> CoplanarMortar<'a> {
    let chart = ChartPatch {
        fluid_faces: ff,
        solid_faces: sf,
        fluid_uv: fu,
        solid_uv: su,
    };
    CoplanarMortar::build_charted(
        fluid,
        solid,
        &[chart],
        options(325, 0.005),
        0.99,
        MortarOptions::default(),
        || false,
    )
    .unwrap()
}
fn rotate(p: [f64; 3]) -> [f64; 3] {
    [-p[1], p[0], p[2]]
}

#[test]
fn nonlinear_transfer_is_objective_and_its_tangent_preserves_work_and_current_moment() {
    let fluid = grid(2, false);
    let solid = grid(3, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    let mortar = ObjectiveMortar::new(
        base(&fluid, &solid, &ff, &sf, &fu, &su),
        parameters(),
        || false,
    )
    .unwrap();
    let displacement: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.01 * p.x * p.y, -0.02 * p.x * p.z, 0.015 * p.y * p.y])
        .collect();
    let velocity: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .map(|(i, _)| {
            [
                (i % 17) as f64 / 11.,
                -((i % 11) as f64) / 9.,
                i as f64 / 90.,
            ]
        })
        .collect();
    let state = mortar.state(&displacement, || false).unwrap();
    let mapped = state.velocity(&velocity, || false).unwrap();
    assert_eq!(
        state.diagnostics().work,
        mortar
            .base()
            .interpolate(&displacement, || false)
            .unwrap()
            .diagnostics
            .work
            + mortar.fluid_vertices().len()
    );
    assert_eq!(
        mapped.diagnostics.work,
        mortar
            .base()
            .interpolate(&velocity, || false)
            .unwrap()
            .diagnostics
            .work
            + mortar.fluid_vertices().len()
    );
    let force: Vec<_> = mortar
        .fluid_vertices()
        .iter()
        .enumerate()
        .map(|(i, _)| [i as f64, -0.1 * i as f64, 1. - 0.2 * i as f64])
        .collect();
    let transferred = state.distribute_forces(&force, || false).unwrap();
    assert_eq!(
        transferred.diagnostics.work,
        mortar
            .base()
            .distribute_forces(&force, || false)
            .unwrap()
            .diagnostics
            .work
            + mortar.fluid_vertices().len()
    );
    #[cfg(feature = "p2-fsi-circulation")]
    if let Ok(path) = std::env::var("HEART_OBJECTIVE_MORTAR_TRACE") {
        let xyz = |mesh: &TetrahedralMesh| {
            mesh.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let samples:Vec<_>=mortar.base().overlap().transfer.samples().iter().map(|s|serde_json::json!({
            "face":s.face,"position":s.position_m,"bary":s.barycentric,"area":s.area_weight_m2,
        })).collect();
        let fluid_faces: Vec<_> = ff
            .iter()
            .map(|&i| (i, fluid.boundary_faces()[i].vertices()))
            .collect();
        let solid_faces: Vec<_> = sf
            .iter()
            .map(|&i| solid.boundary_faces()[i].vertices())
            .collect();
        let trace = serde_json::json!({"fluid_points":xyz(&fluid),"solid_points":xyz(&solid),
            "fluid_faces":fluid_faces,"solid_faces":solid_faces,"fluid_nodes":mortar.fluid_vertices(),
            "samples":samples,"anchors":mortar.anchors(),"displacement":displacement,"velocity":velocity,
            "mapped_displacement":state.displacement_m(),"mapped_velocity":mapped.values,
            "fluid_forces":force,"solid_forces":transferred.values});
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &trace).unwrap();
    }
    let fw: f64 = force
        .iter()
        .zip(&mapped.values)
        .map(|(&f, &v)| dot(f, v))
        .sum();
    let sw: f64 = transferred
        .values
        .iter()
        .zip(&velocity)
        .map(|(&f, &v)| dot(f, v))
        .sum();
    assert!((fw - sw).abs() < 1e-9);
    let mut moment_error = 0f64;
    for k in 0..3 {
        let fm: f64 = mortar
            .fluid_vertices()
            .iter()
            .zip(state.displacement_m())
            .zip(&force)
            .map(|((&i, u), &f)| {
                let p = fluid.vertices_m()[i];
                cross([p.x + u[0], p.y + u[1], p.z + u[2]], f)[k]
            })
            .sum();
        let sm: f64 = solid
            .vertices_m()
            .iter()
            .zip(&displacement)
            .zip(&transferred.values)
            .map(|((p, u), &f)| cross([p.x + u[0], p.y + u[1], p.z + u[2]], f)[k])
            .sum();
        moment_error = moment_error.max((fm - sm).abs());
        assert!(
            (force.iter().map(|f| f[k]).sum::<f64>()
                - transferred.values.iter().map(|f| f[k]).sum::<f64>())
            .abs()
                < 1e-10
        );
    }
    assert!(moment_error < 1e-10);
    let omega = [0.3, -0.2, 0.1];
    let translation = [0.4, -0.1, 0.5];
    let rigid: Vec<_> = solid
        .vertices_m()
        .iter()
        .zip(&displacement)
        .map(|(p, u)| {
            let w = cross(omega, [p.x + u[0], p.y + u[1], p.z + u[2]]);
            std::array::from_fn(|k| translation[k] + w[k])
        })
        .collect();
    let rigid_fluid = state.velocity(&rigid, || false).unwrap();
    let mut rigid_error = 0f64;
    for ((&i, u), v) in mortar
        .fluid_vertices()
        .iter()
        .zip(state.displacement_m())
        .zip(&rigid_fluid.values)
    {
        let p = fluid.vertices_m()[i];
        let w = cross(omega, [p.x + u[0], p.y + u[1], p.z + u[2]]);
        for k in 0..3 {
            rigid_error = rigid_error.max((v[k] - translation[k] - w[k]).abs());
        }
    }
    assert!(rigid_error < 1e-10);
    let eps = 1e-6;
    let perturb = |sign: f64| {
        displacement
            .iter()
            .zip(&velocity)
            .map(|(u, v)| std::array::from_fn(|k| u[k] + sign * eps * v[k]))
            .collect::<Vec<[f64; 3]>>()
    };
    let plus = mortar.state(&perturb(1.), || false).unwrap();
    let minus = mortar.state(&perturb(-1.), || false).unwrap();
    let mut tangent_error = 0f64;
    for ((a, b), v) in plus
        .displacement_m()
        .iter()
        .zip(minus.displacement_m())
        .zip(&mapped.values)
    {
        for k in 0..3 {
            tangent_error = tangent_error.max(((a[k] - b[k]) / (2. * eps) - v[k]).abs());
        }
    }
    assert!(tangent_error < 1e-8);
    let t = [0.25, -0.33, 0.1];
    let rotated: Vec<_> = solid
        .vertices_m()
        .iter()
        .zip(&displacement)
        .map(|(p, u)| {
            let q = rotate([p.x + u[0], p.y + u[1], p.z + u[2]]);
            [q[0] + t[0] - p.x, q[1] + t[1] - p.y, q[2] + t[2] - p.z]
        })
        .collect();
    let rotated_state = mortar.state(&rotated, || false).unwrap();
    let mut objectivity_error = 0f64;
    for ((&i, u), r) in mortar
        .fluid_vertices()
        .iter()
        .zip(state.displacement_m())
        .zip(rotated_state.displacement_m())
    {
        let p = fluid.vertices_m()[i];
        let q = rotate([p.x + u[0], p.y + u[1], p.z + u[2]]);
        for k in 0..3 {
            objectivity_error =
                objectivity_error.max(([p.x, p.y, p.z][k] + r[k] - q[k] - t[k]).abs());
        }
    }
    assert!(objectivity_error < 1e-10);
    // For a Newmark step with dt=1 and zero initial velocity, the current
    // stepper's secant wall velocity is 2*F(u); the instantaneous tangent is
    // J(u)*(2*u). These differ for this nonlinear map.
    let step_velocity: Vec<_> = displacement.iter().map(|u| u.map(|x| 2. * x)).collect();
    let tangent_step = state.velocity(&step_velocity, || false).unwrap();
    let mut secant_error = 0f64;
    for (u, v) in state.displacement_m().iter().zip(&tangent_step.values) {
        for k in 0..3 {
            secant_error = secant_error.max((2. * u[k] - v[k]).abs());
        }
    }
    assert!(secant_error > 1e-10);
    println!(
        "objective_transfer moment_error={} work_error={} rigid_error={} tangent_error={} objectivity_error={} secant_tangent_error={}",
        moment_error,
        (fw - sw).abs(),
        rigid_error,
        tangent_error,
        objectivity_error,
        secant_error
    );
}

#[test]
fn objective_transfer_rejects_degenerate_anchor_geometry_and_conflicting_modes() {
    let fluid = grid(2, false);
    let solid = grid(3, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    let corrected = base(&fluid, &solid, &ff, &sf, &fu, &su)
        .with_rigid_motion_correction(
            RigidCorrectionOptions {
                minimum_normalized_pivot: 1e-10,
                maximum_relative_gap: 0.05,
            },
            || false,
        )
        .unwrap();
    assert!(matches!(
        ObjectiveMortar::new(corrected, parameters(), || false),
        Err(Error::InvalidInput(
            "objective mortar requires uncorrected base"
        ))
    ));
    assert!(matches!(
        ObjectiveMortar::new(
            base(&fluid, &solid, &ff, &sf, &fu, &su),
            ObjectiveOptions {
                maximum_relative_gap: 0.,
                ..parameters()
            },
            || false
        ),
        Err(Error::InvalidInput("objective mortar reference gap"))
    ));
    assert!(matches!(
        ObjectiveMortar::new(
            base(&fluid, &solid, &ff, &sf, &fu, &su),
            parameters(),
            || true
        ),
        Err(Error::Cancelled)
    ));
    let mortar = ObjectiveMortar::new(
        base(&fluid, &solid, &ff, &sf, &fu, &su),
        parameters(),
        || false,
    )
    .unwrap();
    let anchors = mortar.anchors();
    let mut u = vec![[0.; 3]; solid.vertices_m().len()];
    let p = solid.vertices_m()[anchors[0]];
    let q = solid.vertices_m()[anchors[1]];
    u[anchors[1]] = [p.x - q.x, p.y - q.y, p.z - q.z];
    assert!(matches!(
        mortar.state(&u, || false),
        Err(Error::InvalidInput("objective mortar anchor geometry"))
    ));
    let p = solid.vertices_m()[anchors[0]];
    let q = solid.vertices_m()[anchors[1]];
    let r = solid.vertices_m()[anchors[2]];
    u[anchors[1]] = [0.; 3];
    u[anchors[2]] = [
        p.x + 0.5 * (q.x - p.x) - r.x,
        p.y + 0.5 * (q.y - p.y) - r.y,
        p.z + 0.5 * (q.z - p.z) - r.z,
    ];
    assert!(matches!(
        mortar.state(&u, || false),
        Err(Error::InvalidInput("objective mortar anchor geometry"))
    ));
}

fn secant_limits(panels: usize) -> ObjectiveSecantOptions {
    ObjectiveSecantOptions {
        quadrature_panels: panels,
        absolute_displacement_tolerance_m: 1e-11,
        relative_displacement_tolerance: 1e-11,
        maximum_path_intervals: 1024,
        maximum_total_work: 100_000_000_000,
    }
}

#[test]
fn objective_path_secant_preserves_finite_motion_work_and_translations() {
    let fluid = grid(2, false);
    let solid = grid(3, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    let mortar = ObjectiveMortar::new(
        base(&fluid, &solid, &ff, &sf, &fu, &su),
        parameters(),
        || false,
    )
    .unwrap();
    let old: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.01 * p.y, -0.01 * p.x, 0.005 * p.x * p.y])
        .collect();
    let angle: f64 = 1.1;
    let new: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| {
            [
                angle.cos() * p.x - angle.sin() * p.y - p.x + 0.01 * p.x * p.y,
                angle.sin() * p.x + angle.cos() * p.y - p.y - 0.01 * p.x * p.z,
                0.02 * p.x + 0.015 * p.y * p.y,
            ]
        })
        .collect();
    let secant = mortar
        .secant(&old, &new, secant_limits(16), || false)
        .unwrap();
    assert_eq!(secant.diagnostics().quadrature_points, 64);
    assert!(secant.diagnostics().path_intervals_checked > 1);
    assert!(
        secant.diagnostics().maximum_displacement_error_m
            <= secant.diagnostics().displacement_tolerance_m
    );
    let increment: Vec<[f64; 3]> = old
        .iter()
        .zip(&new)
        .map(|(a, b)| std::array::from_fn(|k| b[k] - a[k]))
        .collect();
    let transfer = secant.velocity(&increment, || false).unwrap();
    let error = secant
        .start()
        .displacement_m()
        .iter()
        .zip(secant.end().displacement_m())
        .zip(&transfer.values)
        .flat_map(|((a, b), mapped)| (0..3).map(move |k| (b[k] - a[k] - mapped[k]).abs()))
        .fold(0f64, f64::max);
    assert!(error <= secant.diagnostics().displacement_tolerance_m);
    let velocity: Vec<[f64; 3]> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .map(|(i, _)| [(i % 11) as f64 / 7., -(i as f64) / 30., (i % 7) as f64 / 9.])
        .collect();
    let forces: Vec<[f64; 3]> = mortar
        .fluid_vertices()
        .iter()
        .enumerate()
        .map(|(i, _)| [i as f64 / 5., -0.2 * i as f64, 1. - 0.1 * i as f64])
        .collect();
    let mapped_velocity = secant.velocity(&velocity, || false).unwrap();
    let mapped_forces = secant.distribute_forces(&forces, || false).unwrap();
    let fluid_work: f64 = forces
        .iter()
        .zip(&mapped_velocity.values)
        .map(|(&f, &v)| dot(f, v))
        .sum();
    let solid_work: f64 = mapped_forces
        .values
        .iter()
        .zip(&velocity)
        .map(|(&f, &v)| dot(f, v))
        .sum();
    assert!((fluid_work - solid_work).abs() < 1e-9);
    let constant = vec![[0.3, -0.2, 0.1]; solid.vertices_m().len()];
    let translation = secant.velocity(&constant, || false).unwrap();
    assert!(
        translation
            .values
            .iter()
            .all(|x| (0..3).all(|k| (x[k] - constant[0][k]).abs() < 1e-10))
    );
    let reversed = mortar
        .secant(&new, &old, secant_limits(16), || false)
        .unwrap();
    let reverse_velocity = reversed.velocity(&velocity, || false).unwrap();
    assert!(
        mapped_velocity
            .values
            .iter()
            .zip(&reverse_velocity.values)
            .all(|(a, b)| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-10))
    );
    assert!(matches!(
        secant.velocity(&velocity[..velocity.len() - 1], || false),
        Err(Error::InvalidInput("objective secant transfer input"))
    ));
    assert!(matches!(
        secant.distribute_forces(&forces, || true),
        Err(Error::Cancelled)
    ));
    #[cfg(feature = "p2-fsi-circulation")]
    if let Ok(path) = std::env::var("HEART_OBJECTIVE_SECANT_TRACE") {
        let xyz = |mesh: &TetrahedralMesh| {
            mesh.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let samples: Vec<_> = mortar.base().overlap().transfer.samples().iter().map(|s|serde_json::json!({
            "face":s.face,"position":s.position_m,"bary":s.barycentric,"area":s.area_weight_m2,
        })).collect();
        let fluid_faces: Vec<_> = ff
            .iter()
            .map(|&i| (i, fluid.boundary_faces()[i].vertices()))
            .collect();
        let solid_faces: Vec<_> = sf
            .iter()
            .map(|&i| solid.boundary_faces()[i].vertices())
            .collect();
        let trace = serde_json::json!({"fluid_points":xyz(&fluid),"solid_points":xyz(&solid),"fluid_faces":fluid_faces,
            "solid_faces":solid_faces,"fluid_nodes":mortar.fluid_vertices(),"samples":samples,"anchors":mortar.anchors(),
            "old_displacement":old,"new_displacement":new,"start":secant.start().displacement_m(),"end":secant.end().displacement_m(),
            "velocity":velocity,"mapped_velocity":mapped_velocity.values,"fluid_forces":forces,"solid_forces":mapped_forces.values,
            "secant_tolerance_m":secant.diagnostics().displacement_tolerance_m,"secant_error_m":error,
            "quadrature_points":secant.diagnostics().quadrature_points,"path_intervals":secant.diagnostics().path_intervals_checked});
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &trace).unwrap();
    }
    eprintln!(
        "objective_secant_error_m={error:.3e} virtual_work_error={:.3e} path_intervals={}",
        (fluid_work - solid_work).abs(),
        secant.diagnostics().path_intervals_checked
    );
}

#[test]
fn objective_path_secant_rejects_uncertified_and_degenerate_paths() {
    let fluid = grid(2, false);
    let solid = grid(3, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    let mortar = ObjectiveMortar::new(
        base(&fluid, &solid, &ff, &sf, &fu, &su),
        parameters(),
        || false,
    )
    .unwrap();
    let old = vec![[0.; 3]; solid.vertices_m().len()];
    let collapsed: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [-2. * p.x, -2. * p.y, -2. * p.z])
        .collect();
    assert!(mortar.state(&old, || false).is_ok() && mortar.state(&collapsed, || false).is_ok());
    assert!(matches!(
        mortar.secant(&old, &collapsed, secant_limits(4), || false),
        Err(Error::InvalidInput("objective mortar anchor geometry"))
    ));
    // The singularity lies away from both endpoints and away from the first
    // interval midpoint; conservative subdivision must still reject it.
    let off_mid: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [-(10. / 3.) * p.x, -(10. / 3.) * p.y, -(10. / 3.) * p.z])
        .collect();
    assert!(mortar.state(&off_mid, || false).is_ok());
    assert!(matches!(
        mortar.secant(&old, &off_mid, secant_limits(4), || false),
        Err(Error::InvalidInput("objective mortar anchor geometry"))
    ));
    // Near-rigid translation does not require division by its tiny strain.
    let nearly_rigid: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.2 + 1e-14 * p.x, -0.1 + 1e-14 * p.y, 0.3 + 1e-14 * p.z])
        .collect();
    let mut near_limits = secant_limits(1);
    near_limits.maximum_path_intervals = 1;
    let near = mortar
        .secant(&old, &nearly_rigid, near_limits, || false)
        .unwrap();
    assert_eq!(near.diagnostics().path_intervals_checked, 1);
    assert!(
        near.diagnostics().maximum_displacement_error_m
            <= near.diagnostics().displacement_tolerance_m
    );
    let angle: f64 = 1.1;
    let rotation: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| {
            [
                angle.cos() * p.x - angle.sin() * p.y - p.x,
                angle.sin() * p.x + angle.cos() * p.y - p.y,
                0.,
            ]
        })
        .collect();
    let mut underresolved = secant_limits(1);
    underresolved.absolute_displacement_tolerance_m = 1e-16;
    underresolved.relative_displacement_tolerance = 0.;
    assert!(matches!(
        mortar.secant(&old, &rotation, underresolved, || false),
        Err(Error::Numerical("objective secant did not meet tolerance"))
    ));
    let mut limits = secant_limits(4);
    limits.maximum_path_intervals = 1;
    assert!(matches!(
        mortar.secant(&old, &rotation, limits, || false),
        Err(Error::ResourceLimit("objective secant path"))
    ));
    let mut limits = secant_limits(4);
    limits.maximum_total_work = 1;
    assert!(matches!(
        mortar.secant(&old, &rotation, limits, || false),
        Err(Error::ResourceLimit("objective secant work"))
    ));
    let mut limits = secant_limits(0);
    limits.maximum_total_work = usize::MAX;
    assert!(matches!(
        mortar.secant(&old, &rotation, limits, || false),
        Err(Error::InvalidInput("objective secant options"))
    ));
    assert!(matches!(
        mortar.secant(&old, &rotation, secant_limits(4), || true),
        Err(Error::Cancelled)
    ));
    let mut bad = old.clone();
    bad[0][0] = f64::NAN;
    assert!(matches!(
        mortar.secant(&bad, &rotation, secant_limits(4), || false),
        Err(Error::InvalidInput("objective mortar displacement"))
    ));
}

fn midpoint_limits() -> ObjectiveMidpointOptions {
    ObjectiveMidpointOptions {
        secant: secant_limits(16),
        absolute_stage_velocity_tolerance_m_s: 1e-9,
        relative_stage_velocity_tolerance: 0.,
        absolute_endpoint_velocity_tolerance_m_s: 1.,
        relative_endpoint_velocity_tolerance: 0.,
        maximum_total_work: 300_000_000_000,
    }
}

fn midpoint_force_limits() -> ObjectiveMidpointForceLimits {
    ObjectiveMidpointForceLimits {
        absolute_power_tolerance_w: 1e-8,
        relative_power_tolerance: 0.,
        absolute_resultant_tolerance_n: 1e-8,
        relative_resultant_tolerance: 0.,
        absolute_moment_tolerance_nm: 1.,
        relative_moment_tolerance: 0.,
        maximum_total_work: 200_000_000_000,
    }
}

#[test]
fn objective_midpoint_preserves_history_and_checks_stage_balances() {
    let fluid = grid(2, false);
    let solid = grid(3, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    let mortar = ObjectiveMortar::new(
        base(&fluid, &solid, &ff, &sf, &fu, &su),
        parameters(),
        || false,
    )
    .unwrap();
    let old: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.01 * p.y, -0.01 * p.x, 0.005 * p.x * p.y])
        .collect();
    let angle: f64 = 1.1;
    let new: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| {
            [
                angle.cos() * p.x - angle.sin() * p.y - p.x + 0.01 * p.x * p.y,
                angle.sin() * p.x + angle.cos() * p.y - p.y - 0.01 * p.x * p.z,
                0.02 * p.x + 0.015 * p.y * p.y,
            ]
        })
        .collect();
    let next: Vec<[f64; 3]> = old
        .iter()
        .zip(&new)
        .map(|(a, b)| std::array::from_fn(|k| b[k] + 0.08 * (b[k] - a[k])))
        .collect();
    let velocity: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.02 * p.y, -0.01 * p.x, 0.003 * p.x])
        .collect();
    let dt = 1.;
    let first = mortar
        .midpoint_step(&old, &new, &velocity, dt, midpoint_limits(), || false)
        .unwrap();
    let second = mortar
        .continue_midpoint_step(&first, &next, dt, midpoint_limits(), || false)
        .unwrap();
    let initial_wall = first
        .secant()
        .start()
        .velocity(&velocity, || false)
        .unwrap()
        .values;
    for i in 0..old.len() {
        for k in 0..3 {
            assert!(
                (first.structural_stage_velocity_m_s()[i][k] - (new[i][k] - old[i][k]) / dt).abs()
                    < 1e-12
            );
            assert!(
                (first.structural_endpoint_velocity_m_s()[i][k] + velocity[i][k]
                    - 2. * first.structural_stage_velocity_m_s()[i][k])
                    .abs()
                    < 1e-12
            );
            assert!(
                (second.structural_endpoint_velocity_m_s()[i][k]
                    + first.structural_endpoint_velocity_m_s()[i][k]
                    - 2. * second.structural_stage_velocity_m_s()[i][k])
                    .abs()
                    < 1e-12
            );
        }
    }
    for (i, old_wall) in initial_wall.iter().enumerate() {
        for (k, prior) in old_wall.iter().enumerate() {
            assert!(
                (first.wall_endpoint_velocity_m_s()[i][k] + prior
                    - 2. * first.wall_stage_velocity_m_s()[i][k])
                    .abs()
                    < 1e-12
            );
            assert!(
                (second.wall_endpoint_velocity_m_s()[i][k]
                    + first.wall_endpoint_velocity_m_s()[i][k]
                    - 2. * second.wall_stage_velocity_m_s()[i][k])
                    .abs()
                    < 1e-12
            );
        }
    }
    assert!(
        first.diagnostics().stage_velocity_error_m_s
            <= first.diagnostics().stage_velocity_tolerance_m_s
    );
    assert!(first.diagnostics().endpoint_velocity_error_m_s > 1e-12);
    let strict = ObjectiveMidpointOptions {
        absolute_endpoint_velocity_tolerance_m_s: 1e-14,
        ..midpoint_limits()
    };
    assert!(matches!(
        mortar.midpoint_step(&old, &new, &velocity, dt, strict, || false),
        Err(Error::Numerical("objective midpoint endpoint velocity"))
    ));
    let mut wrong = new.clone();
    wrong[0][0] += 0.01;
    assert!(matches!(
        mortar.continue_midpoint_step_with_state(
            &first,
            &wrong,
            &next,
            first.structural_endpoint_velocity_m_s(),
            dt,
            1e-6,
            1e-6,
            midpoint_limits(),
            || false
        ),
        Err(Error::InvalidInput("objective midpoint history mismatch"))
    ));
    let mut wrong_velocity = first.structural_endpoint_velocity_m_s().to_vec();
    wrong_velocity[0][1] += 0.01;
    assert!(matches!(
        mortar.continue_midpoint_step_with_state(
            &first,
            &new,
            &next,
            &wrong_velocity,
            dt,
            1e-6,
            1e-6,
            midpoint_limits(),
            || false
        ),
        Err(Error::InvalidInput("objective midpoint history mismatch"))
    ));
    let other = ObjectiveMortar::new(
        base(&fluid, &solid, &ff, &sf, &fu, &su),
        parameters(),
        || false,
    )
    .unwrap();
    assert!(matches!(
        other.continue_midpoint_step(&first, &next, dt, midpoint_limits(), || false),
        Err(Error::InvalidInput("objective midpoint history mismatch"))
    ));
    assert!(matches!(
        mortar.midpoint_step(&old, &new, &velocity, 0., midpoint_limits(), || false),
        Err(Error::InvalidInput("objective midpoint options"))
    ));
    assert!(matches!(
        mortar.midpoint_step(
            &old,
            &new,
            &velocity,
            dt,
            ObjectiveMidpointOptions {
                maximum_total_work: 1,
                ..midpoint_limits()
            },
            || false
        ),
        Err(Error::ResourceLimit("objective midpoint work"))
    ));
    assert!(matches!(
        mortar.midpoint_step(&old, &new, &velocity, dt, midpoint_limits(), || true),
        Err(Error::Cancelled)
    ));
    let forces: Vec<_> = mortar
        .fluid_vertices()
        .iter()
        .enumerate()
        .map(|(i, _)| [i as f64 / 5., -0.2 * i as f64, 1. - 0.1 * i as f64])
        .collect();
    let result = first
        .distribute_forces(&forces, midpoint_force_limits(), || false)
        .unwrap();
    let fluid_power: f64 = forces
        .iter()
        .zip(first.wall_stage_velocity_m_s())
        .map(|(&f, &v)| dot(f, v))
        .sum();
    let solid_power: f64 = result
        .structural
        .values
        .iter()
        .zip(first.structural_stage_velocity_m_s())
        .map(|(&f, &v)| dot(f, v))
        .sum();
    assert!((result.fluid_power_w - fluid_power).abs() < 1e-10);
    assert!((result.structural_power_w - solid_power).abs() < 1e-10);
    assert!((fluid_power - solid_power).abs() < 1e-8);
    let mut fm = [0.; 3];
    let mut sm = [0.; 3];
    let origin = fluid.vertices_m()[mortar.fluid_vertices()[0]];
    for (i, &node) in mortar.fluid_vertices().iter().enumerate() {
        let p = fluid.vertices_m()[node];
        let a = first.secant().start().displacement_m()[i];
        let b = first.secant().end().displacement_m()[i];
        let r = [
            p.x - origin.x + 0.5 * (a[0] + b[0]),
            p.y - origin.y + 0.5 * (a[1] + b[1]),
            p.z - origin.z + 0.5 * (a[2] + b[2]),
        ];
        let m = cross(r, forces[i]);
        for k in 0..3 {
            fm[k] += m[k];
        }
    }
    for (i, p) in solid.vertices_m().iter().enumerate() {
        let r = [
            p.x - origin.x + 0.5 * (old[i][0] + new[i][0]),
            p.y - origin.y + 0.5 * (old[i][1] + new[i][1]),
            p.z - origin.z + 0.5 * (old[i][2] + new[i][2]),
        ];
        let m = cross(r, result.structural.values[i]);
        for k in 0..3 {
            sm[k] += m[k];
        }
    }
    for k in 0..3 {
        assert!((result.moment_residual_nm[k] - (fm[k] - sm[k])).abs() < 1e-10);
    }
    assert!(result.moment_residual_nm.iter().any(|m| m.abs() > 1e-12));
    assert!(matches!(
        first.distribute_forces(
            &forces,
            ObjectiveMidpointForceLimits {
                absolute_moment_tolerance_nm: 1e-14,
                ..midpoint_force_limits()
            },
            || false
        ),
        Err(Error::Numerical("objective midpoint moment"))
    ));
    assert!(matches!(
        first.distribute_forces(
            &forces,
            ObjectiveMidpointForceLimits {
                maximum_total_work: 1,
                ..midpoint_force_limits()
            },
            || false
        ),
        Err(Error::ResourceLimit("objective midpoint force work"))
    ));
    let mut bad_forces = forces.clone();
    bad_forces[0][0] = f64::NAN;
    assert!(matches!(
        first.distribute_forces(&bad_forces, midpoint_force_limits(), || false),
        Err(Error::InvalidInput("objective midpoint forces"))
    ));
    let huge_forces = vec![[f64::MAX; 3]; forces.len()];
    assert!(
        first
            .distribute_forces(&huge_forces, midpoint_force_limits(), || false)
            .is_err()
    );
    assert!(matches!(
        first.distribute_forces(&forces[..forces.len() - 1], midpoint_force_limits(), || {
            false
        }),
        Err(Error::InvalidInput("objective midpoint forces"))
    ));
    assert!(matches!(
        first.distribute_forces(&forces, midpoint_force_limits(), || true),
        Err(Error::Cancelled)
    ));
    #[cfg(feature = "p2-fsi-circulation")]
    if let Ok(path) = std::env::var("HEART_OBJECTIVE_MIDPOINT_TRACE") {
        let xyz = |mesh: &TetrahedralMesh| {
            mesh.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let samples: Vec<_> = mortar.base().overlap().transfer.samples().iter().map(|s|serde_json::json!({"face":s.face,"position":s.position_m,"bary":s.barycentric,"area":s.area_weight_m2})).collect();
        let fluid_faces: Vec<_> = ff
            .iter()
            .map(|&i| (i, fluid.boundary_faces()[i].vertices()))
            .collect();
        let solid_faces: Vec<_> = sf
            .iter()
            .map(|&i| (i, solid.boundary_faces()[i].vertices()))
            .collect();
        let trace = serde_json::json!({"fluid_points":xyz(&fluid),"solid_points":xyz(&solid),"fluid_faces":fluid_faces,"solid_faces":solid_faces,"fluid_nodes":mortar.fluid_vertices(),"samples":samples,"anchors":mortar.anchors(),
          "old":old,"new":new,"next":next,"dt":dt,"velocity":velocity,"start":first.secant().start().displacement_m(),"end":first.secant().end().displacement_m(),"next_end":second.secant().end().displacement_m(),
          "stage_s":first.structural_stage_velocity_m_s(),"endpoint_s":first.structural_endpoint_velocity_m_s(),"stage_f":first.wall_stage_velocity_m_s(),"endpoint_f":first.wall_endpoint_velocity_m_s(),"next_stage_f":second.wall_stage_velocity_m_s(),"next_endpoint_f":second.wall_endpoint_velocity_m_s(),
          "endpoint_error":first.diagnostics().endpoint_velocity_error_m_s,"fluid_forces":forces,"solid_forces":result.structural.values,"fluid_power":result.fluid_power_w,"solid_power":result.structural_power_w,"resultant":result.resultant_residual_n,"moment":result.moment_residual_nm});
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &trace).unwrap();
    }
    println!(
        "midpoint stage error={} endpoint error={} moment={:?}",
        first.diagnostics().stage_velocity_error_m_s,
        first.diagnostics().endpoint_velocity_error_m_s,
        result.moment_residual_nm
    );
}
