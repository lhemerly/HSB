use hemo_geom::{HalfEdgeMesh, Point3, TriangleMesh, Vector3};
use hemo_intervene::{Capsule, ExpansionField, VertexWeights};

/// Synthetic stenosed tube, two open ports, 40 mm long. All interior vertices
/// are eligible for motion; only the two boundary rings are fixed.
pub fn fixture(
    rings: usize,
    around: usize,
    segments: usize,
    offset: Vector3<f64>,
) -> (HalfEdgeMesh, ExpansionField, VertexWeights) {
    let mut vertices = Vec::new();
    let mut weights = Vec::new();
    let mut triangles = Vec::new();
    for j in 0..rings {
        let s = j as f64 / (rings - 1) as f64;
        let radius = 0.0015 - 0.0005 * (std::f64::consts::PI * s).sin().powi(2);
        for i in 0..around {
            let theta = std::f64::consts::TAU * i as f64 / around as f64;
            vertices
                .push(Point3::new(radius * theta.cos(), radius * theta.sin(), 0.04 * s) + offset);
            weights.push(if j == 0 || j + 1 == rings { 0.0 } else { 1.0 });
            if j + 1 < rings {
                let a = (j * around + i) as u32;
                let b = (j * around + (i + 1) % around) as u32;
                let c = b + around as u32;
                let d = a + around as u32;
                triangles.extend([[a, b, c], [a, c, d]]);
            }
        }
    }
    let capsules = (0..segments)
        .map(|i| {
            let a = -0.002 + 0.044 * i as f64 / segments as f64;
            let b = -0.002 + 0.044 * (i + 1) as f64 / segments as f64;
            Capsule::new(
                Point3::new(0.0, 0.0, a) + offset,
                Point3::new(0.0, 0.0, b) + offset,
                0.0025,
            )
            .unwrap()
        })
        .collect();
    (
        HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles).unwrap()).unwrap(),
        ExpansionField::new(capsules, if segments > 1 { 0.0001 } else { 0.0 }).unwrap(),
        VertexWeights::new(weights).unwrap(),
    )
}
