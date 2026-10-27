#![cfg(feature = "surface-traction")]

use hemo_core::uom::si::{
    dynamic_viscosity::pascal_second, pressure::pascal, velocity::meter_per_second,
};
use hemo_core::{DynamicViscosity, Error, Pressure, Velocity, blood::ViscosityModel};
use hemo_coupling::surface_traction::{FluidTractionTransfer, StructuralSample, fluid_samples};
use hemo_fields::VolumeFields;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{Constraint, Material, Options, solve};

fn mesh(solid: bool, reverse: bool) -> TetrahedralMesh {
    let mut points = [
        [0., 0., 0.],
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., if solid { -1. } else { 1. }],
    ];
    if reverse {
        points.swap(1, 2);
    }
    TetrahedralMesh::new(
        points
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap()
}

fn interface_face(mesh: &TetrahedralMesh) -> usize {
    mesh.boundary_faces()
        .iter()
        .position(|f| {
            f.vertices()
                .iter()
                .all(|i| mesh.vertices_m()[*i as usize].z == 0.)
        })
        .unwrap()
}

fn mapped_samples(
    fluid: &TetrahedralMesh,
    solid: &TetrahedralMesh,
    face: usize,
) -> Vec<StructuralSample> {
    let target_face = interface_face(solid);
    let vertices = solid.boundary_faces()[target_face].vertices();
    fluid_samples(fluid, &[face], || false)
        .unwrap()
        .iter()
        .map(|sample| {
            let [x, y, _] = sample.position_m;
            let weights = vertices.map(|id| {
                let p = solid.vertices_m()[id as usize];
                if p.x == 1. {
                    x
                } else if p.y == 1. {
                    y
                } else {
                    1. - x - y
                }
            });
            StructuralSample {
                face: target_face,
                barycentric: weights,
            }
        })
        .collect()
}

fn fields(
    mesh: &TetrahedralMesh,
    x_gradient: f64,
    y_gradient: f64,
    pressure: bool,
) -> VolumeFields<'_> {
    let v: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [2. * p.z, p.z, 4. * p.z].map(Velocity::new::<meter_per_second>))
        .collect();
    let p: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| Pressure::new::<pascal>(10. + x_gradient * p.x + y_gradient * p.y))
        .collect();
    VolumeFields::evaluate(
        mesh,
        &v,
        pressure.then_some(&p),
        ViscosityModel::Newtonian {
            viscosity: DynamicViscosity::new::<pascal_second>(2.),
        },
        Default::default(),
        || false,
    )
    .unwrap()
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-12, "{a} != {b}");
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
fn p1_pressure_and_full_viscous_traction_match_exact_integrals_and_elasticity() {
    for reverse in [false, true] {
        for (px, py) in [(0., 0.), (6., 3.)] {
            let fluid = mesh(false, reverse);
            let solid = mesh(true, false);
            let face = interface_face(&fluid);
            let mapping = mapped_samples(&fluid, &solid, face);
            let transfer =
                FluidTractionTransfer::new(&fluid, &solid, &[face], &mapping, 1e-14, 0.999, || {
                    false
                })
                .unwrap();
            let fields = fields(&fluid, px, py, true);
            let forces = transfer.forces(&fields, || false).unwrap();
            let area = 0.5;
            let p = [10., 10. + px, 10. + py];
            let psum = p.iter().sum::<f64>();
            let mut expected = vec![[0.; 3]; 4];
            for i in 0..3 {
                // Exact integrals of barycentric products: integral Ni Nj is
                // area/12 off-diagonal and area/6 on the diagonal.
                expected[i] = [
                    4. * area / 3.,
                    2. * area / 3.,
                    16. * area / 3. - area * (psum + p[i]) / 12.,
                ];
            }
            for (a, b) in forces.structural_force_n.iter().zip(&expected) {
                for i in 0..3 {
                    close(a[i], b[i]);
                }
            }
            let solid_vel = [
                [0.3, 0.2, -0.7],
                [1., -2., 0.1],
                [-0.4, 1.2, 0.7],
                [2., 0.1, -0.2],
            ];
            let point_vel = transfer.interpolate(&solid_vel).unwrap();
            let wp: f64 = point_vel
                .iter()
                .zip(&forces.sample_force_n)
                .map(|(a, b)| dot(*a, *b))
                .sum();
            let ws: f64 = solid_vel
                .iter()
                .zip(&forces.structural_force_n)
                .map(|(a, b)| dot(*a, *b))
                .sum();
            close(wp, ws);
            for axis in 0..3 {
                close(
                    forces.sample_force_n.iter().map(|f| f[axis]).sum(),
                    forces.structural_force_n.iter().map(|f| f[axis]).sum(),
                );
                let fluid_m: f64 = transfer
                    .samples()
                    .iter()
                    .zip(&forces.sample_force_n)
                    .map(|(s, f)| cross(s.position_m, *f)[axis])
                    .sum();
                let solid_m: f64 = solid
                    .vertices_m()
                    .iter()
                    .zip(&forces.structural_force_n)
                    .map(|(p, f)| cross([p.x, p.y, p.z], *f)[axis])
                    .sum();
                close(fluid_m, solid_m);
            }
            let supports =
                [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].map(|(vertex, axis)| Constraint {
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
                &forces.structural_force_n,
                &[],
                &supports,
                Options::default(),
                || false,
            )
            .unwrap();
            let b = solve(
                &solid,
                material,
                &expected,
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
fn rejects_wrong_identity_orientation_missing_pressure_and_bad_mappings() {
    let fluid = mesh(false, false);
    let solid = mesh(true, false);
    let other = mesh(false, false);
    let face = interface_face(&fluid);
    let mapping = mapped_samples(&fluid, &solid, face);
    let transfer =
        FluidTractionTransfer::new(&fluid, &solid, &[face], &mapping, 1e-14, 0.999, || false)
            .unwrap();
    assert!(
        transfer
            .forces(&fields(&fluid, 0., 0., false), || false)
            .is_err()
    );
    assert!(
        transfer
            .forces(&fields(&other, 0., 0., true), || false)
            .is_err()
    );
    assert!(matches!(
        transfer.forces(&fields(&fluid, 0., 0., true), || true),
        Err(Error::Cancelled)
    ));
    assert!(fluid_samples(&fluid, &[face, face], || false).is_err());
    assert!(fluid_samples(&fluid, &[usize::MAX], || false).is_err());
    assert!(matches!(
        fluid_samples(&fluid, &[face], || true),
        Err(Error::Cancelled)
    ));
    let wrong_normal = mapped_samples(&fluid, &fluid, face);
    assert!(
        FluidTractionTransfer::new(&fluid, &fluid, &[face], &wrong_normal, 1e-14, 0.999, || {
            false
        })
        .is_err()
    );
    let mut bad = mapping.clone();
    bad[0].face = usize::MAX;
    assert!(
        FluidTractionTransfer::new(&fluid, &solid, &[face], &bad, 1e-14, 0.999, || false).is_err()
    );
    let mut bad = mapping.clone();
    bad[0].barycentric = [1., 0., 0.];
    assert!(
        FluidTractionTransfer::new(&fluid, &solid, &[face], &bad, 1e-14, 0.999, || false).is_err()
    );
    assert!(
        FluidTractionTransfer::new(&fluid, &solid, &[face], &mapping, 1e-14, 0., || false).is_err()
    );
}
