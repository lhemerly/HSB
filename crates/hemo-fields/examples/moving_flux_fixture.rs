//! Small multi-cell fixture for an independent moving-flux audit.
use hemo_fields::{
    conservative_flux::FluxTopology,
    moving_flux::{LedgerOptions, MovingFluxLedger, ScalarOptions, advance_scalar},
};
use hemo_geom::{
    Point3,
    moving_volume::{MotionOptions, trial},
    volume::TetrahedralMesh,
};
use serde_json::json;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let idx = |x: usize, y: usize, z: usize| -> u32 { (z * 4 + y * 2 + x) as u32 };
    let mut vertices = Vec::new();
    for z in 0..=1 {
        for y in 0..=1 {
            for x in 0..=1 {
                vertices.push(Point3::new(x as f64, y as f64, z as f64));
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
    let mesh = TetrahedralMesh::new(vertices, cells, Default::default(), || false)?;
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
    })?;
    let topology = FluxTopology::new(&mesh, Default::default(), || false)?;
    let ledger = MovingFluxLedger::build(&topology, &motion, LedgerOptions::default(), || false)?;
    let values = vec![3.25; mesh.cells().len()];
    let step = advance_scalar(
        &ledger,
        &values,
        &vec![0.; ledger.faces().len()],
        &vec![Some(3.25); mesh.boundary_faces().len()],
        ScalarOptions::default(),
        || false,
    )?;
    let points: Vec<_> = mesh
        .vertices_m()
        .iter()
        .zip(motion.endpoint().vertices_m())
        .map(|(p, q)| json!([[p.x, p.y, p.z], [q.x, q.y, q.z]]))
        .collect();
    let cell_records:Vec<_>=mesh.cells().iter().zip(ledger.cells()).zip(&step.concentration).map(|((ids,c),v)|json!({"vertices":ids,"old_volume":c.original_volume_m3,"new_volume":c.endpoint_volume_m3,"swept_sum":c.outward_swept_volume_m3,"residual":c.residual_m3,"scalar":v})).collect();
    let face_records:Vec<_>=topology.faces().iter().zip(ledger.faces()).zip(&step.signed_face_amount).map(|((source,f),v)|json!({"vertices":source.vertices,"owner":f.owner,"neighbour":f.neighbour,"boundary":f.boundary_index,"swept":f.swept_volume_m3,"scalar_amount":v})).collect();
    println!(
        "{}",
        json!({"points":points,"cells":cell_records,"faces":face_records,"old_total":step.old_total_amount,"new_total":step.new_total_amount,"boundary":step.boundary_outward_amount,"balance":step.global_balance_error})
    );
    Ok(())
}
