//! Structured quarter-cylinder research geometry with explicit pressure faces.
use super::*;
use hemo_geom::volume::{BoundaryFace, TetrahedralMesh, VolumeLimits};

pub(super) fn case(
    n: usize,
    modulus: f64,
    pressure: f64,
    limits: VolumeLimits,
) -> Result<(TetrahedralMesh, Value, Value)> {
    if ![2, 4, 8, 16].contains(&n)
        || !pressure.is_finite()
        || !(0.0..=1e10).contains(&pressure)
        || pressure == 0.0
    {
        return Err(
            "cylinder requires 2, 4, 8 or 16 radial divisions and positive pressure <=1e10 Pa"
                .into(),
        );
    }
    let a = 0.005;
    let b = 0.01;
    let length = 0.005;
    let angles = 4 * n;
    let index = |i: usize, j: usize, k: usize| ((k * (angles + 1) + j) * (n + 1) + i) as u32;
    let mut vertices = Vec::new();
    for k in 0..=n {
        for j in 0..=angles {
            let theta = std::f64::consts::FRAC_PI_2 * j as f64 / angles as f64;
            for i in 0..=n {
                let radius = a + (b - a) * i as f64 / n as f64;
                let (x, y) = if j == 0 {
                    (radius, 0.0)
                } else if j == angles {
                    (0.0, radius)
                } else {
                    (radius * theta.cos(), radius * theta.sin())
                };
                vertices.push(hemo_geom::Point3::new(x, y, length * k as f64 / n as f64));
            }
        }
    }
    let mut cells = Vec::new();
    for k in 0..n {
        for j in 0..angles {
            for i in 0..n {
                let [a, b, c, d, e, f, g, h] = [
                    index(i, j, k),
                    index(i + 1, j, k),
                    index(i + 1, j + 1, k),
                    index(i, j + 1, k),
                    index(i, j, k + 1),
                    index(i + 1, j, k + 1),
                    index(i + 1, j + 1, k + 1),
                    index(i, j + 1, k + 1),
                ];
                cells.extend([
                    [a, b, c, g],
                    [a, c, d, g],
                    [a, d, h, g],
                    [a, h, e, g],
                    [a, e, f, g],
                    [a, f, b, g],
                ]);
            }
        }
    }
    let mesh = TetrahedralMesh::new(vertices, cells, limits, || false)?;
    let ijk = |v: u32| {
        let v = v as usize;
        [
            v % (n + 1),
            (v / (n + 1)) % (angles + 1),
            v / ((n + 1) * (angles + 1)),
        ]
    };
    let select = |axis: usize, value: usize| -> Vec<[u32; 3]> {
        mesh.boundary_faces()
            .iter()
            .filter(|f| f.vertices().iter().all(|&v| ijk(v)[axis] == value))
            .map(BoundaryFace::vertices)
            .collect()
    };
    let boundaries = vec![
        json!({"type":"zero_displacement","directions":[true,false,false],"faces":select(1,angles)}),
        json!({"type":"zero_displacement","directions":[false,true,false],"faces":select(1,0)}),
        json!({"type":"zero_displacement","directions":[false,false,true],"faces":select(2,0)}),
        json!({"type":"zero_displacement","directions":[false,false,true],"faces":select(2,n)}),
        json!({"type":"normal_traction","outward_pa":-pressure,"faces":select(0,0)}),
    ];
    let input = json!({"schema":"heart-native-solid-case-v1","mesh":"mesh.vtu","coordinate_units":"m","young_modulus_pa":modulus,"poisson_ratio":0.3,"boundaries":boundaries});
    let analytical = json!({"schema":"heart-solid-cylinder-analytical-v1","inner_radius_m":a,"outer_radius_m":b,"length_m":length,"young_modulus_pa":modulus,"poisson_ratio":0.3,"internal_pressure_pa":pressure,"radial_divisions":n,"angular_divisions":angles,"axial_divisions":n,"constraint":"plane strain: zero normal motion on both axial ends, radial-plane symmetry, tangential motion free","reference":"https://solidmechanics.org/Text/Chapter4_1/Chapter4_1.php section 4.1.9, epsilon_zz=0, outer pressure=0","scope":"faceted idealized static linear-elastic quarter cylinder; no anatomical, nonlinear tissue, dynamic or clinical validation"});
    Ok((mesh, input, analytical))
}
