//! Sign-resolved two-cell scalar fixture with prescribed constant face flux.
use hemo_fields::{
    conservative_flux::FluxTopology,
    moving_flux::{
        GrossFluxOptions, LedgerOptions, MovingFluxLedger, ScalarOptions, advance_scalar,
        advance_scalar_constant_physical_flux, advance_scalar_with_gross_constant_flux,
        constant_physical_flux_ranges,
    },
};
use hemo_geom::{
    Point3,
    moving_volume::{MotionOptions, trial},
    volume::TetrahedralMesh,
};
use serde_json::json;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mesh = TetrahedralMesh::new(
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(0., 0., 1.),
            Point3::new(0., 0., -1.),
        ],
        vec![[0, 1, 2, 3], [0, 2, 1, 4]],
        Default::default(),
        || false,
    )?;
    let displacement: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x, -0.5 * p.y, 0.1])
        .collect();
    let motion = trial(&mesh, &displacement, 1., MotionOptions::default(), || false)?;
    let topology = FluxTopology::new(&mesh, Default::default(), || false)?;
    let ledger = MovingFluxLedger::build(&topology, &motion, LedgerOptions::default(), || false)?;
    let q: Vec<_> = topology
        .faces()
        .iter()
        .map(|f| f.area_m2 * f.outward_normal[2] * 0.106)
        .collect();
    let ranges = constant_physical_flux_ranges(&ledger, &q, || false)?;
    let input = [1., 2.];
    let boundary = vec![Some(3.); mesh.boundary_faces().len()];
    let ordinary = advance_scalar(
        &ledger,
        &input,
        &q,
        &boundary,
        ScalarOptions::default(),
        || false,
    )?;
    let guarded = advance_scalar_constant_physical_flux(
        &ledger,
        &input,
        &q,
        &boundary,
        ScalarOptions::default(),
        || false,
    );
    let gross = advance_scalar_with_gross_constant_flux(
        &ledger,
        &input,
        &q,
        &boundary,
        ScalarOptions::default(),
        GrossFluxOptions::default(),
        || false,
    )?;
    let uniform = advance_scalar_with_gross_constant_flux(
        &ledger,
        &[3., 3.],
        &q,
        &boundary,
        ScalarOptions::default(),
        GrossFluxOptions::default(),
        || false,
    )?;
    let points: Vec<_> = mesh
        .vertices_m()
        .iter()
        .zip(motion.endpoint().vertices_m())
        .map(|(p, q)| json!([[p.x, p.y, p.z], [q.x, q.y, q.z]]))
        .collect();
    let faces:Vec<_>=topology.faces().iter().zip(ledger.faces()).zip(&ranges).zip(&q).map(|(((source,face),range),q)|json!({"vertices":source.vertices,"owner":face.owner,"neighbour":face.neighbour,"physical_volume_m3":q,"swept_volume_m3":face.swept_volume_m3,"minimum_m3_per_step":range.minimum_m3_per_step,"maximum_m3_per_step":range.maximum_m3_per_step})).collect();
    let gross_faces: Vec<_> = gross.gross_relative_volumes.iter().zip(&gross.scalar.signed_face_amount).map(|(g,transfer)| json!({"face":g.face,"outward_m3":g.outward_m3,"inward_m3":g.inward_m3,"sign_crossings":g.sign_crossings,"root_uncertainty_m3":g.root_uncertainty_m3,"net_disagreement_m3":g.net_disagreement_m3,"scalar_transfer":transfer})).collect();
    println!(
        "{}",
        json!({"points":points,"cells":mesh.cells(),"faces":faces,"duration_s":1.,"old_scalar":input,"ordinary_concentration":ordinary.concentration,"ordinary_relative_volume_m3":ordinary.relative_face_volume_m3,"ordinary_balance_error":ordinary.global_balance_error,"guarded_error":guarded.err().map(|e|e.to_string()),"gross_faces":gross_faces,"gross_concentration":gross.scalar.concentration,"gross_boundary_amount":gross.scalar.boundary_outward_amount,"gross_balance_error":gross.scalar.global_balance_error,"gross_maximum_cfl":gross.scalar.maximum_outgoing_cfl,"uniform_concentration":uniform.scalar.concentration})
    );
    Ok(())
}
