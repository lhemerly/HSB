//! Emit a small projected tetrahedral field for an independent dense audit.
#[allow(dead_code)]
#[path = "../tests/support/mod.rs"]
mod support;
use hemo_core::{VolumeRate, uom::si::volume_rate::cubic_meter_per_second};
use hemo_fields::{
    conservative_flux::{BoundaryFlux, FluxTopology},
    rt_face_velocity::{Options, RtFaceVelocity},
};
use serde_json::json;
use std::{fs::OpenOptions, path::Path};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args().nth(1).ok_or("output path")?;
    let mesh = support::grid(3);
    let topology = FluxTopology::new(&mesh, Default::default(), || false)?;
    let velocity = support::velocity(&mesh, |p| [0.2 + 3. * p.x, 2. * p.y, -p.z]);
    let boundary: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .map(|f| {
            if f.outward_normal()[0] > 0.99 {
                BoundaryFlux::Correctable
            } else {
                BoundaryFlux::Prescribed(VolumeRate::new::<cubic_meter_per_second>(
                    if f.outward_normal()[0] < -0.99 {
                        -0.2 * f.area_m2()
                    } else {
                        0.
                    },
                ))
            }
        })
        .collect();
    let projection = topology.project(&velocity, &boundary, Default::default(), || false)?;
    let rt = RtFaceVelocity::from_projection(&projection, Options::default(), || false)?;
    let weights = [[0.25; 4], [0.1, 0.2, 0.3, 0.4]];
    let samples = (0..mesh.cells().len())
        .map(|i| weights.map(|w| rt.velocity_at_barycentric(i, w).unwrap()))
        .collect::<Vec<_>>();
    let cells = rt
        .cells()
        .iter()
        .map(|c| json!({"flows":c.outward_face_flows_m3_s,"divergence":c.divergence_per_second}))
        .collect::<Vec<_>>();
    let faces=topology.faces().iter().zip(projection.face_flows_m3_s()).map(|(f,q)|json!({"vertices":f.vertices,"owner":f.owner,"neighbour":f.neighbour,"normal":f.outward_normal,"area":f.area_m2,"flow":q})).collect::<Vec<_>>();
    let points = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect::<Vec<_>>();
    let result = json!({"schema":"rt-face-velocity-fixture-v1","vertices":points,"cells":mesh.cells(),"faces":faces,"weights":weights,"samples":samples,"reconstructed":cells,"tolerance":rt.diagnostics().balance_tolerance_m3_s,"projection_iterations":projection.diagnostics().iterations});
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&path))?;
    serde_json::to_writer_pretty(file, &result)?;
    Ok(())
}
