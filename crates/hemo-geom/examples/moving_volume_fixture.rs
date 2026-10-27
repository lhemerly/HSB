//! Small fixed fixture for an independent moving-volume audit.
use hemo_geom::{
    Point3,
    moving_volume::{MotionOptions, trial},
    volume::TetrahedralMesh,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let vertices = vec![
        Point3::new(0., 0., 0.),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 0.),
        Point3::new(0., 0., 1.),
    ];
    let mesh = TetrahedralMesh::new(vertices, vec![[0, 1, 2, 3]], Default::default(), || false)?;
    let d = [
        [0.01, -0.02, 0.03],
        [0.2, -0.05, 0.1],
        [0.07, 0.1, -0.05],
        [-0.04, 0.03, 0.15],
    ];
    let run = trial(&mesh, &d, 0.8, MotionOptions::default(), || false)?;
    for (i, (a, b)) in mesh
        .vertices_m()
        .iter()
        .zip(run.endpoint().vertices_m())
        .enumerate()
    {
        println!(
            "vertex {i} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e}",
            a.x, a.y, a.z, b.x, b.y, b.z
        );
    }
    for (face, record) in mesh.boundary_faces().iter().zip(&run.faces) {
        let [a, b, c] = face.vertices();
        println!(
            "face {} {a} {b} {c} {:.17e} {:.17e}",
            record.boundary_face, record.swept_volume_m3, record.average_mesh_volume_flux_m3_s
        );
    }
    println!(
        "summary {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e}",
        run.duration_s(),
        run.initial_volume_m3,
        run.endpoint_volume_m3,
        run.total_swept_volume_m3,
        run.conservation_residual_m3,
        run.minimum_jacobian_ratio
    );
    Ok(())
}
