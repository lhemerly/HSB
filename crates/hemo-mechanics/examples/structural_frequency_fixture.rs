//! Export the uncoupled structural fixture used by the synthetic FSI study.
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material, Options,
    dynamics::{DynamicBody, FixedDof},
};
use serde_json::json;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("usage: structural_frequency_fixture OUTPUT")?;
    let mut points = Vec::new();
    for x in 0..=1 {
        for y in 0..=1 {
            for z in 0..=1 {
                points.push(Point3::new(
                    x as f64 * 0.001,
                    y as f64 * 0.001,
                    (1. + z as f64 * 0.5) * 0.001,
                ));
            }
        }
    }
    let id = |x: usize, y: usize, z: usize| ((x * 2 + y) * 2 + z) as u32;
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
        let mut cell = [id(0, 0, 0); 4];
        for (i, axis) in order.into_iter().enumerate() {
            p[axis] += 1;
            cell[i + 1] = id(p[0], p[1], p[2]);
        }
        cells.push(cell);
    }
    let mesh = TetrahedralMesh::new(points, cells, Default::default(), || false)?;
    let fixed: Vec<_> = mesh
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 0.0015)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let material = Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    };
    let options = Options {
        absolute_tolerance_n: 1e-16,
        ..Default::default()
    };
    let body = DynamicBody::new(&mesh, material, 1060., &fixed, options, || false)?;
    let bound = body.angular_frequency_upper_bound_rad_s(mesh.cells().len() * 144, || false)?;
    let mut columns = Vec::new();
    for column in 0..mesh.vertices_m().len() * 3 {
        let mut u = vec![[0.; 3]; mesh.vertices_m().len()];
        u[column / 3][column % 3] = 1e-9;
        let e = hemo_mechanics::evaluate(&mesh, material, &u, options, || false)?;
        columns.push(
            e.internal_force_n
                .into_iter()
                .flatten()
                .map(|f| f / 1e-9)
                .collect::<Vec<_>>(),
        );
    }
    let coordinates: Vec<_> = mesh.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect();
    let fixed_dofs: Vec<_> = fixed.iter().map(|f| 3 * f.vertex + f.axis).collect();
    let data = json!({"schema":"structural-frequency-fixture-v1", "coordinates_m":coordinates,"cells":mesh.cells(),
        "density_kg_m3":1060.,"young_modulus_pa":material.young_modulus_pa,"poisson_ratio":material.poisson_ratio,
        "fixed_dofs":fixed_dofs,"mass_kg":body.lumped_mass_kg(),"stiffness_columns_n_per_m":columns,
        "frequency_upper_bound_rad_s":bound});
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)?;
    serde_json::to_writer_pretty(file, &data)?;
    Ok(())
}
