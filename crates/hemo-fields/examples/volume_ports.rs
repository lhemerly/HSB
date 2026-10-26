//! Authored SI boundary fields for independent integral verification, not CFD.
#[allow(dead_code)]
#[path = "../tests/support/mod.rs"]
mod support;
use hemo_core::{Pressure, uom::si::pressure::pascal};
use hemo_fields::ports::{BoundaryPartition, BoundaryRole};
use serde_json::json;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let output = std::env::args()
        .nth(1)
        .ok_or("usage: volume_ports NEW.json")?;
    let mesh = support::grid_shape(2, 3, 4);
    let roles: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .map(|f| {
            let n = f.outward_normal();
            if n[0] < -0.99 {
                BoundaryRole::Port(90)
            } else if n[0] > 0.99 {
                BoundaryRole::Port(7)
            } else if n[1].abs() > 0.99 {
                BoundaryRole::Wall
            } else {
                BoundaryRole::Symmetry
            }
        })
        .collect();
    let partition = BoundaryPartition::new(&mesh, roles, Default::default(), || false)?;
    let mut cases = Vec::new();
    for name in ["uniform", "reversed", "counterflow", "wall_leakage"] {
        let u = support::velocity(&mesh, |x| match name {
            "uniform" => [0.2, 0., 0.],
            "reversed" => [-0.2, 0., 0.],
            "counterflow" => [x.y, 0., 0.],
            _ => [0., 0.1, 0.2],
        });
        let p: Vec<_> = mesh
            .vertices_m()
            .iter()
            .map(|x| {
                Pressure::new::<pascal>(match name {
                    "counterflow" => 10000. + 1e6 * x.y,
                    "wall_leakage" => 10000.,
                    _ => 12000. - 50000. * x.x,
                })
            })
            .collect();
        let result = partition.observe(&u, &p, || false)?;
        let closed = |b: hemo_fields::ports::ClosedBoundaryObservation| {
            json!({
                "outward_flow_m3_s":b.outward_flow_m3_s,
                "maximum_nodal_normal_speed_m_s":b.maximum_nodal_normal_speed_m_s,
            })
        };
        cases.push(json!({
            "name":name,
            "velocity_m_s":u.iter().map(|v|v.map(|x|x.value)).collect::<Vec<_>>(),
            "pressure_pa":p.iter().map(|p|p.value).collect::<Vec<_>>(),
            "ports":result.ports().iter().map(|p|json!({
                "id":p.id,"area_m2":p.area_m2,
                "outward_flow_m3_s":p.outward_flow_m3_s,
                "area_mean_pressure_pa":p.area_mean_pressure_pa,
                "outward_pressure_power_w":p.outward_pressure_power_w,
            })).collect::<Vec<_>>(),
            "wall":closed(result.wall()),"symmetry":closed(result.symmetry()),
            "net_outward_flow_m3_s":result.net_outward_flow_m3_s(),
            "net_outward_pressure_power_w":result.net_outward_pressure_power_w(),
        }));
    }
    let document = json!({
        "schema":"hemo-volume-ports-workflow-v1",
        "scope":"Authored SI boundary integration, not a Navier-Stokes or learned solution.",
        "positions_m":mesh.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),
        "cells":mesh.cells(),
        "boundary":mesh.boundary_faces().iter().zip(partition.roles()).map(|(f,role)|json!({
            "vertices":f.vertices(),"cell":f.cell(),"area_m2":f.area_m2(),"outward_normal":f.outward_normal(),
            "role":match role { BoundaryRole::Wall => json!({"kind":"wall"}), BoundaryRole::Symmetry => json!({"kind":"symmetry"}), BoundaryRole::Port(id) => json!({"kind":"port","id":id}) },
        })).collect::<Vec<_>>(),
        "cases":cases,"scientific_acceptance":false,"full_coupling_complete":false,
    });
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?;
    serde_json::to_writer_pretty(file, &document)?;
    println!("wrote four SI boundary cases");
    Ok(())
}
