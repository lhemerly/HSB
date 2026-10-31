//! Isolate the passive 0D–1D network timestep from the 3D FSI solver.
#[path = "../tests/common/mod.rs"]
mod common;
use hemo_core::{Time, uom::si::time::second};
use serde_json::json;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("usage: tetra_p2_fsi_circulation_control OUTPUT")?;
    let duration = 0.0004;
    let mut cases = Vec::new();
    for n in [1, 2, 4, 8, 16, 32, 64, 128] {
        let mut circulation = common::passive([0., 0.], 0.0001, false);
        let dt = duration / n as f64;
        let mut rows = Vec::new();
        for _ in 0..n {
            let report = circulation.advance(Time::new::<second>(dt))?;
            rows.push(json!({"time_s":circulation.time_seconds(),"network_steps":report.network.steps,
                "network_attempts":report.network.attempts,"pressure_pa":circulation.pressures()?.iter().map(|p| p.value).collect::<Vec<_>>() }));
        }
        let cells: Vec<_> = circulation.network().segments()[0]
            .vessel()
            .cells()
            .map(|c| [c.area.value, c.flow.value])
            .collect();
        cases.push(json!({"outer_steps":n,"dt_s":dt,"pressure_pa":circulation.pressures()?.iter().map(|p|p.value).collect::<Vec<_>>(),
            "volumes_m3":circulation.volumes_m3(), "vessel_cells":cells, "rows":rows}));
    }
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)?;
    serde_json::to_writer_pretty(
        file,
        &json!({"schema":"tetra-p2-fsi-circulation-control-v1", "duration_s":duration,"cases":cases}),
    )?;
    Ok(())
}
