use hemo_core::uom::si::{dynamic_viscosity::pascal_second, velocity::meter_per_second};
use hemo_core::{DynamicViscosity, Velocity, blood::ViscosityModel};
use hemo_geom::{Point3, volume::TetrahedralMesh};

pub fn grid(ny: usize) -> TetrahedralMesh {
    grid_shape(2, ny, 2)
}
pub fn grid_shape(nx: usize, ny: usize, nz: usize) -> TetrahedralMesh {
    let mut points = Vec::new();
    let id = |x, y, z| ((x * (ny + 1) + y) * (nz + 1) + z) as u32;
    for x in 0..=nx {
        for y in 0..=ny {
            for z in 0..=nz {
                points.push(Point3::new(
                    0.02 * x as f64 / nx as f64,
                    0.002 * (2. * y as f64 / ny as f64 - 1.),
                    0.004 * z as f64 / nz as f64,
                ));
            }
        }
    }
    let mut cells = Vec::new();
    for x in 0..nx {
        for y in 0..ny {
            for z in 0..nz {
                for axes in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut p = [x, y, z];
                    let mut t = [id(x, y, z); 4];
                    for (i, axis) in axes.into_iter().enumerate() {
                        p[axis] += 1;
                        t[i + 1] = id(p[0], p[1], p[2]);
                    }
                    cells.push(t);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
pub fn velocity(
    mesh: &TetrahedralMesh,
    field: impl Fn(Point3<f64>) -> [f64; 3],
) -> Vec<[Velocity; 3]> {
    mesh.vertices_m()
        .iter()
        .map(|&p| field(p).map(Velocity::new::<meter_per_second>))
        .collect()
}
pub fn blood() -> ViscosityModel {
    ViscosityModel::Newtonian {
        viscosity: DynamicViscosity::new::<pascal_second>(0.004),
    }
}
pub fn walls(mesh: &TetrahedralMesh) -> Vec<u32> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, f)| f.outward_normal()[1].abs() > 0.999)
        .map(|(i, _)| i as u32)
        .collect()
}
