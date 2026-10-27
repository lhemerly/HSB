//! Temporal refinement of the two-cell sign-resolved moving scalar example.
use hemo_fields::{
    conservative_flux::FluxTopology,
    moving_flux::{
        GrossFluxOptions, LedgerOptions, MovingFluxLedger, ScalarOptions,
        advance_scalar_with_gross_constant_flux,
    },
};
use hemo_geom::{
    Point3,
    moving_volume::{MotionOptions, trial},
    volume::TetrahedralMesh,
};
use serde_json::json;
use std::time::Instant;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let n: usize = std::env::args()
        .nth(1)
        .ok_or("expected substeps")?
        .parse()?;
    if ![1, 2, 4, 8, 16, 32, 64, 128].contains(&n) {
        return Err("invalid substep count".into());
    }
    let start = Instant::now();
    let mut mesh = TetrahedralMesh::new(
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
    let reference = FluxTopology::new(&mesh, Default::default(), || false)?;
    let identity: Vec<_> = reference
        .faces()
        .iter()
        .map(|f| (f.vertices, f.owner, f.neighbour))
        .collect();
    let flux: Vec<_> = reference
        .faces()
        .iter()
        .map(|f| f.area_m2 * f.outward_normal[2] * 0.106)
        .collect();
    let d: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x, -0.5 * p.y, 0.1])
        .collect();
    let mut concentration = vec![1., 2.];
    let mut boundary_total = 0.;
    let mut max_balance: f64 = 0.;
    let mut max_cfl: f64 = 0.;
    let mut roots = 0usize;
    for _ in 0..n {
        let delta: Vec<_> = d.iter().map(|v| v.map(|x| x / n as f64)).collect();
        let motion = trial(
            &mesh,
            &delta,
            1. / n as f64,
            MotionOptions::default(),
            || false,
        )?;
        let topo = FluxTopology::new(&mesh, Default::default(), || false)?;
        if identity
            != topo
                .faces()
                .iter()
                .map(|f| (f.vertices, f.owner, f.neighbour))
                .collect::<Vec<_>>()
        {
            return Err("face identity changed".into());
        }
        let ledger = MovingFluxLedger::build(&topo, &motion, LedgerOptions::default(), || false)?;
        let q: Vec<_> = flux.iter().map(|q| q / n as f64).collect();
        let b = vec![Some(3.); mesh.boundary_faces().len()];
        let result = advance_scalar_with_gross_constant_flux(
            &ledger,
            &concentration,
            &q,
            &b,
            ScalarOptions::default(),
            GrossFluxOptions::default(),
            || false,
        )?;
        boundary_total += result.scalar.boundary_outward_amount;
        max_balance = max_balance.max(result.scalar.global_balance_error.abs());
        max_cfl = max_cfl.max(result.scalar.maximum_outgoing_cfl);
        roots += result
            .gross_relative_volumes
            .iter()
            .map(|x| x.sign_crossings)
            .sum::<usize>();
        concentration = result.scalar.concentration;
        mesh = motion.into_endpoint();
    }
    let volumes: Vec<_> = mesh.cell_geometry().iter().map(|g| g.volume_m3()).collect();
    let final_amount: f64 = volumes.iter().zip(&concentration).map(|(v, c)| v * c).sum();
    let initial_amount = 0.5;
    println!(
        "{}",
        json!({"substeps":n,"final_concentrations":concentration,"final_volumes_m3":volumes,"boundary_amount":boundary_total,"global_balance_error":final_amount-initial_amount+boundary_total,"maximum_step_balance_error":max_balance,"maximum_gross_cfl":max_cfl,"detected_crossings":roots,"seconds":start.elapsed().as_secs_f64()})
    );
    Ok(())
}
