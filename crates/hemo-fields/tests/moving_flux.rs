use hemo_core::Error;
use hemo_fields::{
    conservative_flux::FluxTopology,
    moving_flux::{
        GrossFluxOptions, LedgerOptions, MovingFluxLedger, ScalarOptions, advance_scalar,
        advance_scalar_constant_physical_flux, advance_scalar_with_gross_constant_flux,
        constant_physical_flux_ranges, integrate_constant_physical_flux,
    },
};
use hemo_geom::{
    Point3,
    moving_volume::{MotionOptions, trial},
    volume::TetrahedralMesh,
};
use std::cell::Cell;

fn cube() -> TetrahedralMesh {
    let idx = |x: usize, y: usize, z: usize| -> u32 { (z * 4 + y * 2 + x) as u32 };
    let mut points = Vec::new();
    for z in 0..=1 {
        for y in 0..=1 {
            for x in 0..=1 {
                points.push(Point3::new(x as f64, y as f64, z as f64));
            }
        }
    }
    let mut cells = Vec::new();
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut p = [0, 0, 0];
        let a = idx(p[0], p[1], p[2]);
        p[order[0]] += 1;
        let b = idx(p[0], p[1], p[2]);
        p[order[1]] += 1;
        let c = idx(p[0], p[1], p[2]);
        p[order[2]] += 1;
        let d = idx(p[0], p[1], p[2]);
        cells.push([a, b, c, d]);
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn two_cells() -> TetrahedralMesh {
    let p = vec![
        Point3::new(0., 0., 0.),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 0.),
        Point3::new(0., 0., 1.),
        Point3::new(0., 0., -1.),
    ];
    TetrahedralMesh::new(
        p,
        vec![[0, 1, 2, 3], [0, 2, 1, 4]],
        Default::default(),
        || false,
    )
    .unwrap()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12, "{a} != {b}");
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

#[test]
fn nonuniform_motion_matches_independent_face_quadrature_and_cell_ledgers() {
    let mesh = cube();
    let displacement: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| {
            [
                0.04 * p.x + 0.01 * p.y * p.z,
                -0.03 * p.y + 0.01 * p.x * p.z,
                0.02 * p.z + 0.01 * p.x * p.y,
            ]
        })
        .collect();
    let motion = trial(&mesh, &displacement, 0.5, MotionOptions::default(), || {
        false
    })
    .unwrap();
    let topology = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let ledger =
        MovingFluxLedger::build(&topology, &motion, LedgerOptions::default(), || false).unwrap();
    assert_eq!(ledger.faces().len(), 18);
    assert_eq!(
        ledger
            .faces()
            .iter()
            .filter(|f| f.neighbour.is_some())
            .count(),
        6
    );
    let mut cell_sum = vec![0.; mesh.cells().len()];
    for (face, actual) in topology.faces().iter().zip(ledger.faces()) {
        let ids = face.vertices.map(|i| i as usize);
        let p = ids.map(|i| {
            let q = mesh.vertices_m()[i];
            [q.x, q.y, q.z]
        });
        let d = ids.map(|i| {
            let a = mesh.vertices_m()[i];
            let b = motion.endpoint().vertices_m()[i];
            [b.x - a.x, b.y - a.y, b.z - a.z]
        });
        let orient = dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), face.outward_normal).signum();
        let mean = std::array::from_fn(|i| (d[0][i] + d[1][i] + d[2][i]) / 3.);
        let mut expected = 0.;
        for t in [0.5 - 0.5 / 3f64.sqrt(), 0.5 + 0.5 / 3f64.sqrt()] {
            let q = |i: usize| std::array::from_fn(|j| p[i][j] + t * d[i][j]);
            expected += orient * dot(mean, cross(sub(q(1), q(0)), sub(q(2), q(0)))) / 4.;
        }
        close(actual.swept_volume_m3, expected);
        cell_sum[actual.owner] += expected;
        if let Some(neighbour) = actual.neighbour {
            cell_sum[neighbour] -= expected;
        }
        if let Some(b) = actual.boundary_index {
            close(actual.swept_volume_m3, motion.faces[b].swept_volume_m3);
        }
    }
    for (i, cell) in ledger.cells().iter().enumerate() {
        close(
            cell_sum[i],
            cell.endpoint_volume_m3 - cell.original_volume_m3,
        );
        assert!(cell.residual_m3.abs() <= 1e-12);
    }
    let old = vec![3.25; mesh.cells().len()];
    let physical = vec![0.; ledger.faces().len()];
    let boundary = vec![Some(3.25); mesh.boundary_faces().len()];
    let result = advance_scalar(
        &ledger,
        &old,
        &physical,
        &boundary,
        ScalarOptions::default(),
        || false,
    )
    .unwrap();
    assert_eq!(result.maximum_physical_balance_m3, 0.);
    assert_eq!(result.relative_face_volume_m3.len(), ledger.faces().len());
    for value in result.concentration {
        close(value, 3.25);
    }
    close(
        result.new_total_amount - result.old_total_amount,
        -result.boundary_outward_amount,
    );
    assert!(result.global_balance_error.abs() <= 1e-12);
}

#[test]
fn expansion_and_translation_satisfy_each_cell_geometric_conservation() {
    let mesh = cube();
    let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    for d in [
        mesh.vertices_m()
            .iter()
            .map(|p| [0.1 * p.x, 0.2 * p.y, -0.1 * p.z])
            .collect::<Vec<_>>(),
        vec![[0.125, 0.25, -0.375]; mesh.vertices_m().len()],
    ] {
        let motion = trial(&mesh, &d, 0.5, MotionOptions::default(), || false).unwrap();
        let ledger =
            MovingFluxLedger::build(&topo, &motion, LedgerOptions::default(), || false).unwrap();
        for cell in ledger.cells() {
            assert!(cell.residual_m3.abs() < 1e-12);
        }
        let outer: f64 = ledger
            .faces()
            .iter()
            .filter(|f| f.neighbour.is_none())
            .map(|f| f.swept_volume_m3)
            .sum();
        close(outer, motion.total_swept_volume_m3);
    }
}

#[test]
fn fixed_two_cell_upwind_flow_conserves_and_reverses() {
    let mesh = two_cells();
    let d = vec![[0.; 3]; mesh.vertices_m().len()];
    let motion = trial(&mesh, &d, 1., MotionOptions::default(), || false).unwrap();
    let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let ledger =
        MovingFluxLedger::build(&topo, &motion, LedgerOptions::default(), || false).unwrap();
    let inner = ledger
        .faces()
        .iter()
        .position(|f| f.neighbour.is_some())
        .unwrap();
    let owner = ledger.faces()[inner].owner;
    let other = ledger.faces()[inner].neighbour.unwrap();
    let edge0 = ledger
        .faces()
        .iter()
        .position(|f| f.owner == owner && f.neighbour.is_none())
        .unwrap();
    let edge1 = ledger
        .faces()
        .iter()
        .position(|f| f.owner == other && f.neighbour.is_none())
        .unwrap();
    let old = [1., 2.];
    let vol = ledger.cells()[owner].original_volume_m3;
    for direction in [1., -1.] {
        let mut q = vec![0.; ledger.faces().len()];
        q[inner] = direction * 0.02;
        q[edge0] = -direction * 0.02;
        q[edge1] = direction * 0.02;
        let mut boundary = vec![None; mesh.boundary_faces().len()];
        let inlet = if direction > 0. { edge0 } else { edge1 };
        boundary[ledger.faces()[inlet].boundary_index.unwrap()] = Some(4.);
        let r = advance_scalar(
            &ledger,
            &old,
            &q,
            &boundary,
            ScalarOptions::default(),
            || false,
        )
        .unwrap();
        let (expected_owner, expected_other) = if direction > 0. {
            (
                old[owner] * vol + 0.02 * (4. - old[owner]),
                old[other] * vol + 0.02 * (old[owner] - old[other]),
            )
        } else {
            (
                old[owner] * vol + 0.02 * (old[other] - old[owner]),
                old[other] * vol + 0.02 * (4. - old[other]),
            )
        };
        close(r.concentration[owner], expected_owner / vol);
        close(r.concentration[other], expected_other / vol);
        let donor = if direction > 0. {
            old[owner]
        } else {
            old[other]
        };
        close(r.signed_face_amount[inner], direction * 0.02 * donor);
        close(
            r.new_total_amount - r.old_total_amount,
            -r.boundary_outward_amount,
        );
    }
    let zero = advance_scalar(
        &ledger,
        &old,
        &vec![0.; ledger.faces().len()],
        &vec![None; mesh.boundary_faces().len()],
        ScalarOptions::default(),
        || false,
    )
    .unwrap();
    for (a, b) in zero.concentration.iter().zip(old) {
        close(*a, b);
    }
}

#[test]
fn rejects_wrong_identity_divergence_missing_data_cfl_and_cancellation() {
    let mesh = two_cells();
    let different = two_cells();
    let d = vec![[0.; 3]; mesh.vertices_m().len()];
    let mut motion = trial(&mesh, &d, 1., MotionOptions::default(), || false).unwrap();
    let other_motion = trial(&different, &d, 1., MotionOptions::default(), || false).unwrap();
    let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    assert!(
        MovingFluxLedger::build(&topo, &other_motion, LedgerOptions::default(), || false).is_err()
    );
    motion.faces[0].swept_volume_m3 += 1.;
    assert!(MovingFluxLedger::build(&topo, &motion, LedgerOptions::default(), || false).is_err());
    motion.faces[0].swept_volume_m3 -= 1.;
    let limits = LedgerOptions {
        maximum_faces: 1,
        ..LedgerOptions::default()
    };
    assert!(matches!(
        MovingFluxLedger::build(&topo, &motion, limits, || false),
        Err(Error::ResourceLimit(_))
    ));
    let ledger =
        MovingFluxLedger::build(&topo, &motion, LedgerOptions::default(), || false).unwrap();
    let inner = ledger
        .faces()
        .iter()
        .position(|f| f.neighbour.is_some())
        .unwrap();
    let a = ledger.faces()[inner].owner;
    let b = ledger.faces()[inner].neighbour.unwrap();
    let edge_a = ledger
        .faces()
        .iter()
        .position(|f| f.owner == a && f.neighbour.is_none())
        .unwrap();
    let edge_b = ledger
        .faces()
        .iter()
        .position(|f| f.owner == b && f.neighbour.is_none())
        .unwrap();
    let old = [1., 2.];
    let none = vec![None; mesh.boundary_faces().len()];
    let mut q = vec![0.; ledger.faces().len()];
    q[inner] = 0.02;
    assert!(advance_scalar(&ledger, &old, &q, &none, ScalarOptions::default(), || false).is_err());
    q[edge_a] = -0.02;
    q[edge_b] = 0.02;
    assert!(advance_scalar(&ledger, &old, &q, &none, ScalarOptions::default(), || false).is_err());
    let mut boundary = none.clone();
    boundary[ledger.faces()[edge_a].boundary_index.unwrap()] = Some(4.);
    assert!(
        advance_scalar(
            &ledger,
            &[-1., 2.],
            &q,
            &boundary,
            ScalarOptions::default(),
            || false
        )
        .is_err()
    );
    let scale = 20.;
    for v in &mut q {
        *v *= scale;
    }
    assert!(
        advance_scalar(
            &ledger,
            &old,
            &q,
            &boundary,
            ScalarOptions::default(),
            || false
        )
        .is_err()
    );
    let calls = Cell::new(0);
    assert!(matches!(
        advance_scalar(
            &ledger,
            &old,
            &q,
            &boundary,
            ScalarOptions::default(),
            || {
                let n = calls.get() + 1;
                calls.set(n);
                n >= 2
            }
        ),
        Err(Error::Cancelled)
    ));
    assert_eq!(old, [1., 2.]);
}

#[test]
fn guarded_constant_flux_detects_internal_reversal_hidden_by_endpoints() {
    let mesh = two_cells();
    let displacement: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x, -0.5 * p.y, 0.1])
        .collect();
    let motion = trial(&mesh, &displacement, 1., MotionOptions::default(), || false).unwrap();
    let topology = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let ledger =
        MovingFluxLedger::build(&topology, &motion, LedgerOptions::default(), || false).unwrap();
    let q: Vec<_> = topology
        .faces()
        .iter()
        .map(|f| f.area_m2 * f.outward_normal[2] * 0.106)
        .collect();
    let face = ledger
        .faces()
        .iter()
        .position(|f| f.neighbour.is_some())
        .unwrap();
    let orientation = topology.faces()[face].outward_normal[2];
    let r = constant_physical_flux_ranges(&ledger, &q, || false).unwrap();
    // Independently evaluate the moving triangles, not the reconstructed polynomial.
    for (i, face) in topology.faces().iter().enumerate() {
        let ids = face.vertices.map(|j| j as usize);
        let p = ids.map(|j| {
            let x = mesh.vertices_m()[j];
            [x.x, x.y, x.z]
        });
        let d = ids.map(|j| {
            let x = motion.endpoint().vertices_m()[j];
            sub(
                [x.x, x.y, x.z],
                p[ids.iter().position(|id| *id == j).unwrap()],
            )
        });
        let orient = dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), face.outward_normal).signum();
        let mean: [f64; 3] = std::array::from_fn(|j| (d[0][j] + d[1][j] + d[2][j]) / 3.);
        let (mut sampled_min, mut sampled_max) = (f64::INFINITY, f64::NEG_INFINITY);
        for j in 0..=1000 {
            let t = j as f64 / 1000.;
            let pos = |k: usize| std::array::from_fn(|axis| p[k][axis] + t * d[k][axis]);
            let relative =
                q[i] - orient * dot(mean, cross(sub(pos(1), pos(0)), sub(pos(2), pos(0)))) / 2.;
            sampled_min = sampled_min.min(relative);
            sampled_max = sampled_max.max(relative);
            assert!(
                relative >= r[i].minimum_m3_per_step - 1e-12
                    && relative <= r[i].maximum_m3_per_step + 1e-12
            );
        }
        assert!((sampled_min - r[i].minimum_m3_per_step).abs() < 1e-6);
        assert!((sampled_max - r[i].maximum_m3_per_step).abs() < 1e-6);
    }
    // Analytical face-relative flux: n_z * (0.003 - 0.025s + 0.025s²).
    let endpoint = orientation * 0.003;
    let middle = orientation * -0.00325;
    close(r[face].minimum_m3_per_step, endpoint.min(middle));
    close(r[face].maximum_m3_per_step, endpoint.max(middle));
    assert!(endpoint * middle < 0.);
    let scalar = [1., 2.];
    let boundary = vec![Some(3.); mesh.boundary_faces().len()];
    let net = advance_scalar(
        &ledger,
        &scalar,
        &q,
        &boundary,
        ScalarOptions::default(),
        || false,
    )
    .unwrap();
    close(
        net.relative_face_volume_m3[face],
        orientation * (0.003 - 0.025 / 2. + 0.025 / 3.),
    );
    assert!(matches!(
        advance_scalar_constant_physical_flux(
            &ledger,
            &scalar,
            &q,
            &boundary,
            ScalarOptions::default(),
            || false
        ),
        Err(Error::InvalidInput(
            "relative face flux reverses within step"
        ))
    ));
    assert_eq!(scalar, [1., 2.]);
}

#[test]
fn constant_flux_guard_preserves_nonreversing_scalar_results_and_validates_inputs() {
    let mesh = two_cells();
    let displacement = vec![[0.; 3]; mesh.vertices_m().len()];
    let motion = trial(&mesh, &displacement, 1., MotionOptions::default(), || false).unwrap();
    let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let ledger =
        MovingFluxLedger::build(&topo, &motion, LedgerOptions::default(), || false).unwrap();
    let q: Vec<_> = topo
        .faces()
        .iter()
        .map(|f| f.area_m2 * f.outward_normal[2] * 0.02)
        .collect();
    let scalar = [1., 2.];
    let boundary = vec![Some(4.); mesh.boundary_faces().len()];
    let ordinary = advance_scalar(
        &ledger,
        &scalar,
        &q,
        &boundary,
        ScalarOptions::default(),
        || false,
    )
    .unwrap();
    let guarded = advance_scalar_constant_physical_flux(
        &ledger,
        &scalar,
        &q,
        &boundary,
        ScalarOptions::default(),
        || false,
    )
    .unwrap();
    assert_eq!(ordinary.concentration, guarded.scalar.concentration);
    assert_eq!(
        ordinary.signed_face_amount,
        guarded.scalar.signed_face_amount
    );
    for (i, r) in guarded.relative_flux_ranges.iter().enumerate() {
        close(r.minimum_m3_per_step, q[i]);
        close(r.maximum_m3_per_step, q[i]);
    }
    assert!(constant_physical_flux_ranges(&ledger, &q[..1], || false).is_err());
    let mut bad = q.clone();
    bad[0] = f64::NAN;
    assert!(constant_physical_flux_ranges(&ledger, &bad, || false).is_err());
    assert!(matches!(
        advance_scalar_constant_physical_flux(
            &ledger,
            &scalar,
            &q,
            &boundary,
            ScalarOptions::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
    assert_eq!(scalar, [1., 2.]);
}

#[test]
fn constant_flux_ranges_allow_tangent_touch_and_capture_translation() {
    let mesh = two_cells();
    let topology = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    // The shared face scales by (1+s)(1-s/2), peaking at 9/8.
    let d: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x, -0.5 * p.y, 0.125])
        .collect();
    let motion = trial(&mesh, &d, 1., MotionOptions::default(), || false).unwrap();
    let ledger =
        MovingFluxLedger::build(&topology, &motion, LedgerOptions::default(), || false).unwrap();
    let inner = ledger
        .faces()
        .iter()
        .position(|f| f.neighbour.is_some())
        .unwrap();
    let q: Vec<_> = topology
        .faces()
        .iter()
        .map(|f| f.area_m2 * f.outward_normal[2] * 0.140625)
        .collect();
    let range = constant_physical_flux_ranges(&ledger, &q, || false).unwrap()[inner];
    if topology.faces()[inner].outward_normal[2] > 0. {
        close(range.minimum_m3_per_step, 0.);
        close(range.maximum_m3_per_step, 0.0078125);
    } else {
        close(range.minimum_m3_per_step, -0.0078125);
        close(range.maximum_m3_per_step, 0.);
    }
    assert!(!(range.minimum_m3_per_step < 0. && range.maximum_m3_per_step > 0.));
    let translation = vec![[0.125, 0.0625, -0.125]; mesh.vertices_m().len()];
    let motion = trial(&mesh, &translation, 1., MotionOptions::default(), || false).unwrap();
    let ledger =
        MovingFluxLedger::build(&topology, &motion, LedgerOptions::default(), || false).unwrap();
    let physical = vec![0.; ledger.faces().len()];
    let old = [1., 2.];
    let boundary = vec![Some(3.); mesh.boundary_faces().len()];
    let checked = advance_scalar_constant_physical_flux(
        &ledger,
        &old,
        &physical,
        &boundary,
        ScalarOptions::default(),
        || false,
    )
    .unwrap();
    let plain = advance_scalar(
        &ledger,
        &old,
        &physical,
        &boundary,
        ScalarOptions::default(),
        || false,
    )
    .unwrap();
    assert_eq!(checked.scalar.concentration, plain.concentration);
    for range in checked.relative_flux_ranges {
        close(range.minimum_m3_per_step, range.maximum_m3_per_step);
    }
}

#[test]
fn gross_transport_handles_hidden_reversal_without_mutation() {
    let mesh = two_cells();
    let d: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x, -0.5 * p.y, 0.1])
        .collect();
    let motion = trial(&mesh, &d, 1., MotionOptions::default(), || false).unwrap();
    let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let ledger =
        MovingFluxLedger::build(&topo, &motion, LedgerOptions::default(), || false).unwrap();
    let q: Vec<_> = topo
        .faces()
        .iter()
        .map(|f| f.area_m2 * f.outward_normal[2] * 0.106)
        .collect();
    let values = [1., 2.];
    let boundary = vec![Some(3.); mesh.boundary_faces().len()];
    let result = advance_scalar_with_gross_constant_flux(
        &ledger,
        &values,
        &q,
        &boundary,
        ScalarOptions::default(),
        GrossFluxOptions::default(),
        || false,
    )
    .unwrap();
    let face = ledger
        .faces()
        .iter()
        .position(|f| f.neighbour.is_some())
        .unwrap();
    let relative = result.gross_relative_volumes[face];
    assert_eq!(relative.sign_crossings, 2);
    assert!(relative.outward_m3 > 0. && relative.inward_m3 > 0.);
    close(
        relative.outward_m3 - relative.inward_m3,
        result.scalar.relative_face_volume_m3[face],
    );
    let f = ledger.faces()[face];
    let expected =
        relative.outward_m3 * values[f.owner] - relative.inward_m3 * values[f.neighbour.unwrap()];
    close(expected, result.scalar.signed_face_amount[face]);
    let old = advance_scalar(
        &ledger,
        &values,
        &q,
        &boundary,
        ScalarOptions::default(),
        || false,
    )
    .unwrap();
    assert!((old.signed_face_amount[face] - result.scalar.signed_face_amount[face]).abs() > 1e-5);
    close(
        result.scalar.new_total_amount - result.scalar.old_total_amount,
        -result.scalar.boundary_outward_amount,
    );
    assert_eq!(values, [1., 2.]);
    let uniform = [3., 3.];
    let uniform_result = advance_scalar_with_gross_constant_flux(
        &ledger,
        &uniform,
        &q,
        &boundary,
        ScalarOptions::default(),
        GrossFluxOptions::default(),
        || false,
    )
    .unwrap();
    for value in uniform_result.scalar.concentration {
        close(value, 3.);
    }
    let missing = vec![None; mesh.boundary_faces().len()];
    assert!(
        advance_scalar_with_gross_constant_flux(
            &ledger,
            &values,
            &q,
            &missing,
            ScalarOptions::default(),
            GrossFluxOptions::default(),
            || false
        )
        .is_err()
    );
    let limited = GrossFluxOptions {
        maximum_root_evaluations: 1,
        ..GrossFluxOptions::default()
    };
    assert!(matches!(
        integrate_constant_physical_flux(&ledger, &q, limited, || false),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        advance_scalar_with_gross_constant_flux(
            &ledger,
            &values,
            &q,
            &boundary,
            ScalarOptions::default(),
            GrossFluxOptions::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
}

#[test]
fn gross_nonreversing_transport_matches_prior_path() {
    let mesh = two_cells();
    let d = vec![[0.; 3]; mesh.vertices_m().len()];
    let motion = trial(&mesh, &d, 1., MotionOptions::default(), || false).unwrap();
    let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let ledger =
        MovingFluxLedger::build(&topo, &motion, LedgerOptions::default(), || false).unwrap();
    let q: Vec<_> = topo
        .faces()
        .iter()
        .map(|f| f.area_m2 * f.outward_normal[2] * 0.02)
        .collect();
    let values = [1., 2.];
    let boundary = vec![Some(4.); mesh.boundary_faces().len()];
    let prior = advance_scalar(
        &ledger,
        &values,
        &q,
        &boundary,
        ScalarOptions::default(),
        || false,
    )
    .unwrap();
    let gross = advance_scalar_with_gross_constant_flux(
        &ledger,
        &values,
        &q,
        &boundary,
        ScalarOptions::default(),
        GrossFluxOptions::default(),
        || false,
    )
    .unwrap();
    for (a, b) in prior.concentration.iter().zip(&gross.scalar.concentration) {
        close(*a, *b);
    }
    for (a, b) in prior
        .signed_face_amount
        .iter()
        .zip(&gross.scalar.signed_face_amount)
    {
        close(*a, *b);
    }
    let invalid = GrossFluxOptions {
        absolute_volume_tolerance_m3: f64::NAN,
        ..GrossFluxOptions::default()
    };
    assert!(integrate_constant_physical_flux(&ledger, &q, invalid, || false).is_err());
    assert!(
        integrate_constant_physical_flux(&ledger, &q[..1], GrossFluxOptions::default(), || false)
            .is_err()
    );
}

#[test]
fn gross_cfl_rejects_counterflow_even_when_net_cfl_passes() {
    let mesh = two_cells();
    let displacement: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x, -0.5 * p.y, 9.])
        .collect();
    let motion = trial(&mesh, &displacement, 1., MotionOptions::default(), || false).unwrap();
    let topo = FluxTopology::new(&mesh, Default::default(), || false).unwrap();
    let ledger =
        MovingFluxLedger::build(&topo, &motion, LedgerOptions::default(), || false).unwrap();
    let q: Vec<_> = topo
        .faces()
        .iter()
        .map(|f| f.area_m2 * f.outward_normal[2] * 9.54)
        .collect();
    let scalar = [1., 2.];
    let boundary = vec![Some(3.); mesh.boundary_faces().len()];
    let net = advance_scalar(
        &ledger,
        &scalar,
        &q,
        &boundary,
        ScalarOptions::default(),
        || false,
    )
    .unwrap();
    assert!(net.maximum_outgoing_cfl < 1.);
    let outcome = advance_scalar_with_gross_constant_flux(
        &ledger,
        &scalar,
        &q,
        &boundary,
        ScalarOptions::default(),
        GrossFluxOptions::default(),
        || false,
    );
    assert!(matches!(
        outcome,
        Err(Error::InvalidInput(
            "gross moving scalar outgoing CFL exceeds one"
        ))
    ));
    assert_eq!(scalar, [1., 2.]);
}
