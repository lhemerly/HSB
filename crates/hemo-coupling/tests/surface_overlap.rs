#![cfg(feature = "surface-traction")]
use hemo_core::uom::si::{
    dynamic_viscosity::pascal_second, pressure::pascal, velocity::meter_per_second,
};
use hemo_core::{DynamicViscosity, Error, Pressure, Velocity, blood::ViscosityModel};
use hemo_coupling::surface_overlap::{OverlapOptions, build};
use hemo_coupling::surface_traction::{FluidTractionTransfer, StructuralSample, fluid_samples};
use hemo_fields::VolumeFields;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{Constraint, Material, Options, solve};

fn mesh(solid: bool, variant: bool, shift: f64) -> TetrahedralMesh {
    let mut points = [
        [0., 0., shift],
        [1., 0., shift],
        [1., 1., shift],
        [0., 1., shift],
        [0.5, 0.5, shift + if solid { -1. } else { 1. }],
    ];
    let mut cells = if solid {
        vec![[0, 1, 3, 4], [1, 2, 3, 4]]
    } else {
        vec![[0, 1, 2, 4], [0, 2, 3, 4]]
    };
    if variant {
        points.swap(1, 3);
        for cell in &mut cells {
            for id in cell.iter_mut() {
                if *id == 1 {
                    *id = 3;
                } else if *id == 3 {
                    *id = 1;
                }
            }
            cell.reverse();
        }
        cells.reverse();
    }
    TetrahedralMesh::new(
        points
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        cells,
        Default::default(),
        || false,
    )
    .unwrap()
}
fn patch(mesh: &TetrahedralMesh, z: f64) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, f)| {
            f.vertices()
                .iter()
                .all(|id| mesh.vertices_m()[*id as usize].z == z)
        })
        .map(|(i, _)| i)
        .collect()
}
fn options() -> OverlapOptions {
    OverlapOptions {
        distance_tolerance_m: 1e-12,
        relative_area_tolerance: 1e-10,
        maximum_pair_checks: 100,
    }
}
fn transformed(mesh: &TetrahedralMesh, f: impl Fn([f64; 3]) -> [f64; 3]) -> TetrahedralMesh {
    let vertices = mesh
        .vertices_m()
        .iter()
        .map(|p| {
            let v = f([p.x, p.y, p.z]);
            Point3::new(v[0], v[1], v[2])
        })
        .collect();
    TetrahedralMesh::new(vertices, mesh.cells().to_vec(), Default::default(), || {
        false
    })
    .unwrap()
}
fn base_patch(mesh: &TetrahedralMesh) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, face)| face.vertices().iter().all(|id| *id < 4))
        .map(|(i, _)| i)
        .collect()
}
fn fields(mesh: &TetrahedralMesh, px: f64, py: f64) -> VolumeFields<'_> {
    let vel: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [2. * p.z, p.z, 4. * p.z].map(Velocity::new::<meter_per_second>))
        .collect();
    let pres: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| Pressure::new::<pascal>(10. + px * p.x + py * p.y))
        .collect();
    VolumeFields::evaluate(
        mesh,
        &vel,
        Some(&pres),
        ViscosityModel::Newtonian {
            viscosity: DynamicViscosity::new::<pascal_second>(2.),
        },
        Default::default(),
        || false,
    )
    .unwrap()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12, "{a} != {b}");
}
fn unsplit_map(
    fluid: &TetrahedralMesh,
    solid: &TetrahedralMesh,
    ff: &[usize],
    sf: &[usize],
) -> Vec<StructuralSample> {
    fluid_samples(fluid, ff, || false)
        .unwrap()
        .iter()
        .map(|sample| {
            sf.iter()
                .find_map(|&face| {
                    let ids = solid.boundary_faces()[face].vertices();
                    let p = ids.map(|id| solid.vertices_m()[id as usize]);
                    let x = sample.position_m[0];
                    let y = sample.position_m[1];
                    let den = (p[1].y - p[2].y) * (p[0].x - p[2].x)
                        + (p[2].x - p[1].x) * (p[0].y - p[2].y);
                    let a =
                        ((p[1].y - p[2].y) * (x - p[2].x) + (p[2].x - p[1].x) * (y - p[2].y)) / den;
                    let b =
                        ((p[2].y - p[0].y) * (x - p[2].x) + (p[0].x - p[2].x) * (y - p[2].y)) / den;
                    let weights = [a, b, 1. - a - b];
                    weights
                        .iter()
                        .all(|w| *w >= 0. && *w <= 1.)
                        .then_some(StructuralSample {
                            face,
                            barycentric: weights,
                        })
                })
                .unwrap()
        })
        .collect()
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

#[test]
fn crossed_diagonals_integrate_p1_traction_and_power() {
    for variant in [false, true] {
        for (px, py) in [(0., 0.), (6., 3.)] {
            let fluid = mesh(false, variant, 0.);
            let solid = mesh(true, variant, 0.);
            let mut ff = patch(&fluid, 0.);
            let mut sf = patch(&solid, 0.);
            assert_eq!((ff.len(), sf.len()), (2, 2));
            if variant {
                ff.reverse();
                sf.reverse();
            }
            let overlap = build(&fluid, &solid, &ff, &sf, options(), || false).unwrap();
            close(overlap.overlap_area_m2, 1.);
            assert!(overlap.maximum_relative_coverage_error <= 1e-12);
            assert!(overlap.transfer.maximum_reference_gap_m() <= 1e-12);
            assert_eq!(overlap.pair_checks, 6);
            assert!(overlap.transfer.samples().len() >= 12);
            let values = fields(&fluid, px, py);
            let loads = overlap.transfer.forces(&values, || false).unwrap();
            let mut exact = vec![[0.; 3]; solid.vertices_m().len()];
            for &face in &sf {
                let f = solid.boundary_faces()[face];
                let ids = f.vertices();
                let p = ids.map(|id| {
                    let x = solid.vertices_m()[id as usize];
                    10. + px * x.x + py * x.y
                });
                let total = p.iter().sum::<f64>();
                for (j, id) in ids.iter().enumerate() {
                    // Exact P1 pressure times P1 shape integrals over each solid face.
                    exact[*id as usize][0] += 4. * f.area_m2() / 3.;
                    exact[*id as usize][1] += 2. * f.area_m2() / 3.;
                    exact[*id as usize][2] +=
                        16. * f.area_m2() / 3. - f.area_m2() * (total + p[j]) / 12.;
                }
            }
            for (got, want) in loads.structural_force_n.iter().zip(&exact) {
                for i in 0..3 {
                    close(got[i], want[i]);
                }
            }
            let velocity: Vec<_> = solid
                .vertices_m()
                .iter()
                .enumerate()
                .map(|(i, p)| [p.x + 0.1 * i as f64, -2. * p.y, 0.3 * i as f64])
                .collect();
            let point_velocity = overlap.transfer.interpolate(&velocity).unwrap();
            let wp: f64 = point_velocity
                .iter()
                .zip(&loads.sample_force_n)
                .map(|(u, f)| dot(*u, *f))
                .sum();
            let ws: f64 = velocity
                .iter()
                .zip(&loads.structural_force_n)
                .map(|(u, f)| dot(*u, *f))
                .sum();
            close(wp, ws);
            for axis in 0..3 {
                close(
                    loads.sample_force_n.iter().map(|f| f[axis]).sum(),
                    loads.structural_force_n.iter().map(|f| f[axis]).sum(),
                );
                let mf: f64 = overlap
                    .transfer
                    .samples()
                    .iter()
                    .zip(&loads.sample_force_n)
                    .map(|(s, f)| cross(s.position_m, *f)[axis])
                    .sum();
                let ms: f64 = solid
                    .vertices_m()
                    .iter()
                    .zip(&loads.structural_force_n)
                    .map(|(p, f)| cross([p.x, p.y, p.z], *f)[axis])
                    .sum();
                close(mf, ms);
            }
            // Constraints are chosen from geometric coordinates, independent of indexing.
            let index = |x: f64, y: f64| {
                solid
                    .vertices_m()
                    .iter()
                    .position(|p| p.x == x && p.y == y && p.z == 0.)
                    .unwrap()
            };
            let anchor = index(0., 0.);
            let xnode = index(1., 0.);
            let ynode = index(0., 1.);
            let supports = [
                (anchor, 0),
                (anchor, 1),
                (anchor, 2),
                (xnode, 1),
                (xnode, 2),
                (ynode, 2),
            ]
            .map(|(vertex, axis)| Constraint {
                vertex,
                axis,
                displacement_m: 0.,
            });
            let material = Material {
                young_modulus_pa: 1e6,
                poisson_ratio: 0.3,
            };
            let a = solve(
                &solid,
                material,
                &loads.structural_force_n,
                &[],
                &supports,
                Options::default(),
                || false,
            )
            .unwrap();
            let b = solve(
                &solid,
                material,
                &exact,
                &[],
                &supports,
                Options::default(),
                || false,
            )
            .unwrap();
            for (x, y) in a.displacement_m.iter().zip(&b.displacement_m) {
                for i in 0..3 {
                    close(x[i], y[i]);
                }
            }
            close(a.strain_energy_j, b.strain_energy_j);
        }
    }
}

#[test]
fn rejects_invalid_coverage_orientation_budgets_and_cancellation() {
    let fluid = mesh(false, false, 0.);
    let solid = mesh(true, false, 0.);
    let ff = patch(&fluid, 0.);
    let sf = patch(&solid, 0.);
    assert!(build(&fluid, &solid, &ff, &sf[..1], options(), || false).is_err());
    assert!(build(&fluid, &solid, &ff[..1], &sf, options(), || false).is_err());
    assert!(build(&fluid, &solid, &[ff[0], ff[0]], &sf, options(), || false).is_err());
    assert!(build(&fluid, &fluid, &ff, &ff, options(), || false).is_err());
    let shifted = mesh(true, false, 0.02);
    let shifted_faces = patch(&shifted, 0.02);
    assert!(build(&fluid, &shifted, &ff, &shifted_faces, options(), || false).is_err());
    let disjoint = transformed(&solid, |p| [p[0] + 3., p[1], p[2]]);
    assert!(
        build(
            &fluid,
            &disjoint,
            &ff,
            &base_patch(&disjoint),
            options(),
            || false
        )
        .is_err()
    );
    let mut budget = options();
    budget.maximum_pair_checks = 5;
    assert!(matches!(
        build(&fluid, &solid, &ff, &sf, budget, || false),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        build(&fluid, &solid, &ff, &sf, options(), || true),
        Err(Error::Cancelled)
    ));
}

#[test]
fn rotated_translated_patch_preserves_area_and_pressure_force() {
    let fluid = transformed(&mesh(false, false, 0.), |p| {
        [p[2] + 3., p[0] - 2., p[1] + 7.]
    });
    let solid = transformed(&mesh(true, false, 0.), |p| {
        [p[2] + 3., p[0] - 2., p[1] + 7.]
    });
    let overlap = build(
        &fluid,
        &solid,
        &base_patch(&fluid),
        &base_patch(&solid),
        options(),
        || false,
    )
    .unwrap();
    close(overlap.overlap_area_m2, 1.);
    let velocity = vec![[Velocity::new::<meter_per_second>(0.); 3]; fluid.vertices_m().len()];
    let pressure = vec![Pressure::new::<pascal>(7.); fluid.vertices_m().len()];
    let fields = VolumeFields::evaluate(
        &fluid,
        &velocity,
        Some(&pressure),
        ViscosityModel::Newtonian {
            viscosity: DynamicViscosity::new::<pascal_second>(2.),
        },
        Default::default(),
        || false,
    )
    .unwrap();
    let result = overlap.transfer.forces(&fields, || false).unwrap();
    let total = std::array::from_fn::<_, 3, _>(|i| {
        result.structural_force_n.iter().map(|f| f[i]).sum::<f64>()
    });
    for (got, expected) in total.into_iter().zip([-7., 0., 0.]) {
        close(got, expected);
    }
}

#[test]
fn piecewise_fluid_pressure_exposes_unsplit_quadrature_error() {
    let fluid = mesh(false, false, 0.);
    let solid = mesh(true, false, 0.);
    let ff = patch(&fluid, 0.);
    let sf = patch(&solid, 0.);
    let overlap = build(&fluid, &solid, &ff, &sf, options(), || false).unwrap();
    let velocity = vec![[Velocity::new::<meter_per_second>(0.); 3]; fluid.vertices_m().len()];
    let pressure: Vec<_> = fluid
        .vertices_m()
        .iter()
        .map(|p| Pressure::new::<pascal>(10. + 10. * p.x * p.y))
        .collect();
    let fields = VolumeFields::evaluate(
        &fluid,
        &velocity,
        Some(&pressure),
        ViscosityModel::Newtonian {
            viscosity: DynamicViscosity::new::<pascal_second>(2.),
        },
        Default::default(),
        || false,
    )
    .unwrap();
    // The P1 fluid field equals 10 + 10 min(x,y) on the interface.
    // Exact independent piecewise integrals against the four solid P1 bases.
    let pressure_integrals = [15. / 8., 35. / 8., 65. / 24., 35. / 8., 0.];
    let exact = pressure_integrals.map(|p| [0., 0., -p]);
    let split = overlap.transfer.forces(&fields, || false).unwrap();
    for (a, b) in split.structural_force_n.iter().zip(exact) {
        for i in 0..3 {
            close(a[i], b[i]);
        }
    }
    let mapping = unsplit_map(&fluid, &solid, &ff, &sf);
    let unsplit = FluidTractionTransfer::new(&fluid, &solid, &ff, &mapping, 1e-12, 0.999, || false)
        .unwrap()
        .forces(&fields, || false)
        .unwrap();
    let error = unsplit
        .structural_force_n
        .iter()
        .zip(exact)
        .flat_map(|(a, b)| (0..3).map(move |i| (a[i] - b[i]).abs()))
        .fold(0f64, f64::max);
    println!("unsplit maximum nodal force error: {error:.12} N");
    assert!(error > 1e-5);
}

#[test]
fn overlapping_faces_with_distinct_vertex_ids_are_rejected() {
    let nodes = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let inner = [
        [0.2, 0.2, 0.],
        [0.7, 0.2, 0.],
        [0.2, 0.7, 0.],
        [0.3, 0.3, 1.],
    ];
    let points: Vec<_> = nodes
        .iter()
        .chain(inner.iter())
        .map(|p| Point3::new(p[0], p[1], p[2]))
        .collect();
    let overlapping = TetrahedralMesh::new(
        points,
        vec![[0, 1, 2, 3], [4, 5, 6, 7]],
        Default::default(),
        || false,
    )
    .unwrap();
    let solid_nodes = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., -1.]];
    let solid = TetrahedralMesh::new(
        solid_nodes
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap();
    let f = patch(&overlapping, 0.);
    let s = patch(&solid, 0.);
    assert_eq!(f.len(), 2);
    assert!(matches!(
        build(&overlapping, &solid, &f, &s, options(), || false),
        Err(Error::InvalidInput("overlapping faces in interface patch"))
    ));
}
