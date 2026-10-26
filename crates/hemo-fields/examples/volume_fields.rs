//! Synthetic SI field export for independent arithmetic validation.
#[path = "../tests/support/mod.rs"]
mod support;
use hemo_core::uom::si::{pressure::pascal, time::second};
use hemo_core::{Pressure, Time};
use hemo_fields::{VolumeFields, wall_shear_metrics};
use serde_json::json;
use std::{fs::OpenOptions, io::Write, time::Instant};
use support::*;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 2 && args.len() != 3 {
        return Err("usage: volume_fields NEW_OUTPUT.json [BULK_GRID_SIZE]".into());
    }
    let mesh = grid(8);
    let times = [0., 0.5, 1.];
    let amplitudes = [1., -1., 1.];
    let pressure: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| Pressure::new::<pascal>(16000. - 500. * p.x))
        .collect();
    let velocities: Vec<_> = amplitudes
        .iter()
        .map(|a| velocity(&mesh, |p| [a * 0.25 * (1. - (p.y / 0.002).powi(2)), 0., 0.]))
        .collect();
    let frames: Vec<_> = velocities
        .iter()
        .map(|u| {
            VolumeFields::evaluate(
                &mesh,
                u,
                Some(&pressure),
                blood(),
                Default::default(),
                || false,
            )
        })
        .collect::<Result<_, _>>()?;
    let references: Vec<_> = frames.iter().collect();
    let wall = walls(&mesh);
    let metrics = wall_shear_metrics(
        &times.map(Time::new::<second>),
        &references,
        &wall,
        1_000_000,
        || false,
    )?;
    let mut refinements = Vec::new();
    for ny in [4, 8, 16, 32] {
        let mesh = grid(ny);
        let u = velocity(&mesh, |p| [0.25 * (1. - (p.y / 0.002).powi(2)), 0., 0.]);
        let started = Instant::now();
        let fields =
            VolumeFields::evaluate(&mesh, &u, None, blood(), Default::default(), || false)?;
        let seconds = started.elapsed().as_secs_f64();
        let patch = fields.wall_patch(&walls(&mesh))?;
        let shear_error = patch
            .faces()
            .iter()
            .map(|f| (f.wall_shear_pa[0] - 1.).abs())
            .fold(0., f64::max);
        let flow: f64 = mesh
            .boundary_faces()
            .iter()
            .zip(fields.boundary())
            .filter(|(f, _)| f.outward_normal()[0] > 0.999)
            .map(|(_, f)| f.outward_flow_m3_s)
            .sum();
        refinements.push(json!({"ny":ny,"vertices":mesh.vertices_m().len(),"cells":mesh.cells().len(),"maximum_wall_shear_error_pa":shear_error,
            "outlet_flow_m3_s":flow,"analytic_outlet_flow_m3_s":4./3.*0.25*0.002*0.004,"postprocessing_seconds":seconds,
            "divergence_theorem_residual_m3_s":fields.diagnostics().divergence_theorem_residual_m3_s}));
    }
    let bulk = if args.len() == 3 {
        let n: usize = args[2].parse()?;
        if !(2..=48).contains(&n) {
            return Err("bulk grid size must be in 2..=48".into());
        }
        let start = Instant::now();
        let mesh = grid_shape(n, n, n);
        let geometry_seconds = start.elapsed().as_secs_f64();
        let u = velocity(&mesh, |p| [0.25 * (1. - (p.y / 0.002).powi(2)), 0., 0.]);
        let start = Instant::now();
        let fields =
            VolumeFields::evaluate(&mesh, &u, None, blood(), Default::default(), || false)?;
        let fields_seconds = start.elapsed().as_secs_f64();
        let patch = fields.wall_patch(&walls(&mesh))?;
        let error = patch
            .faces()
            .iter()
            .map(|f| (f.wall_shear_pa[0] - 1.).abs())
            .fold(0., f64::max);
        let outlet: f64 = mesh
            .boundary_faces()
            .iter()
            .zip(fields.boundary())
            .filter(|(f, _)| f.outward_normal()[0] > 0.999)
            .map(|(_, f)| f.outward_flow_m3_s)
            .sum();
        Some(
            json!({"n":n,"vertices":mesh.vertices_m().len(),"cells":mesh.cells().len(),"boundary_faces":mesh.boundary_faces().len(),
            "geometry_including_grid_generation_seconds":geometry_seconds,"postprocessing_seconds":fields_seconds,
            "maximum_wall_shear_error_pa":error,"outlet_flow_m3_s":outlet,
            "divergence_theorem_residual_m3_s":fields.diagnostics().divergence_theorem_residual_m3_s}),
        )
    } else {
        None
    };
    let result = json!({"schema":"hemo-si-volume-fields-validation-v1","kind":"manufactured_planar_poiseuille_channel",
        "units":{"position":"m","velocity":"m/s","pressure":"Pa","viscosity":"Pa s","gradient":"1/s","flow":"m3/s","wall_shear":"Pa"},
        "model":"u_x(t,y)=a(t)*0.25*(1-(y/0.002)^2); wall faces are y=+-0.002; z faces represent symmetry planes",
        "viscosity_pa_s":0.004,"wall_shear_convention":"fluid_on_wall_with_outward_fluid_normal",
        "positions_m":mesh.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"cells":mesh.cells(),
        "cell_volumes_m3":mesh.cell_geometry().iter().map(|c|c.volume_m3()).collect::<Vec<_>>(),
        "boundary":mesh.boundary_faces().iter().map(|f|json!({"vertices":f.vertices(),"cell":f.cell(),"outward_normal":f.outward_normal(),"area_m2":f.area_m2()})).collect::<Vec<_>>(),
        "wall_faces":wall,"times_seconds":times,"amplitudes":amplitudes,
        "frames":frames.iter().zip(&velocities).map(|(f,u)|json!({
            "velocity_m_s":u.iter().map(|v|v.map(|x|x.value)).collect::<Vec<_>>(),"pressure_pa":pressure.iter().map(|p|p.value).collect::<Vec<_>>(),
            "gradients_per_second":f.cells().iter().map(|c|c.velocity_gradient_per_second).collect::<Vec<_>>(),
            "shear_rates_per_second":f.cells().iter().map(|c|c.shear_rate_per_second).collect::<Vec<_>>(),
            "boundary_fields":f.boundary().iter().map(|b|json!({"centroid_velocity_m_s":b.centroid_velocity_m_s,"centroid_pressure_pa":b.centroid_pressure_pa,
                "outward_flow_m3_s":b.outward_flow_m3_s,"fluid_on_exterior_tangential_traction_pa":b.fluid_on_exterior_tangential_traction_pa})).collect::<Vec<_>>(),
            "integrated_divergence_m3_s":f.diagnostics().integrated_divergence_m3_s,"net_outward_flow_m3_s":f.diagnostics().net_outward_flow_m3_s
        })).collect::<Vec<_>>(),
        "wall_metrics":metrics.faces().iter().map(|f|json!({"boundary_face":f.boundary_face,"tawss_pa":f.metrics.time_averaged_wss_pa,
            "osi":f.metrics.oscillatory_shear_index,"peak_wss_pa":f.metrics.peak_wss_pa})).collect::<Vec<_>>(),
        "refinements":refinements,"bulk":bulk,"scientific_acceptance":false,"full_system_complete":false});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[1])?;
    serde_json::to_writer_pretty(&mut file, &result)?;
    file.write_all(b"\n")?;
    println!(
        "{}",
        json!({"vertices":mesh.vertices_m().len(),"cells":mesh.cells().len(),"wall_faces":metrics.faces().len(),"refinements":refinements})
    );
    Ok(())
}
