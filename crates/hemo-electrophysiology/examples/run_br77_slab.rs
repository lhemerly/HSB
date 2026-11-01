//! Bounded Heart-side BR77 slab traces, not an external solver comparison.
//! Usage: run_br77_slab REFINEMENT NEW_OUTPUT_DIRECTORY [TIME_FACTOR [VARIANT]].
//! Refinement is 1, 2 or 4; time factor is 1 or 2; variant is cellml or ceps-rounded.
#[path = "../tests/common/br77_slab.rs"]
mod br77_slab;

use hemo_electrophysiology::{
    Conductivity, Model as DiffusionModel,
    beeler_reuter::{EquationVariant, State as CellState},
    beeler_reuter_tissue::{Model as TissueModel, WorkLimits},
};
use std::{
    env,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

const BASE_DT_MS: f64 = 0.0005;
const BASE_STEPS: usize = 40_000;
const BASE_SAMPLE_EVERY: usize = 200;
const BASE_PULSE_STEPS: usize = 2_000;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    if !(2..=4).contains(&args.len()) {
        return Err(
            "usage: run_br77_slab REFINEMENT NEW_OUTPUT_DIRECTORY [TIME_FACTOR [VARIANT]]".into(),
        );
    }
    let refinement: usize = args[0].to_str().ok_or("invalid refinement")?.parse()?;
    if ![1, 2, 4].contains(&refinement) {
        return Err("refinement must be 1, 2 or 4".into());
    }
    let time_factor: usize = if args.len() >= 3 {
        args[2].to_str().ok_or("invalid time factor")?.parse()?
    } else {
        1
    };
    if ![1, 2].contains(&time_factor) {
        return Err("time factor must be 1 or 2".into());
    }
    let (variant, variant_name) = match args.get(3).and_then(|v| v.to_str()) {
        None if args.len() == 2 || args.len() == 3 => (EquationVariant::Cellml, "cellml"),
        Some("cellml") => (EquationVariant::Cellml, "cellml"),
        Some("ceps-rounded") => (EquationVariant::CepsRoundedRates, "ceps-rounded"),
        _ => return Err("variant must be cellml or ceps-rounded".into()),
    };
    let dt_ms = BASE_DT_MS / time_factor as f64;
    let steps = BASE_STEPS * time_factor;
    let sample_every = BASE_SAMPLE_EVERY * time_factor;
    let pulse_steps = BASE_PULSE_STEPS * time_factor;
    let output = Path::new(&args[1]);
    fs::create_dir(output)?;
    let mesh = br77_slab::box_mesh(
        12 * refinement,
        2 * refinement,
        2 * refinement,
        0.0005 / refinement as f64,
    );
    let node_count = mesh.vertices_m().len();
    let cell_count = mesh.cells().len();
    let node_work = node_count.checked_mul(steps).ok_or("nodal work overflow")?;
    let cell_work = cell_count.checked_mul(steps).ok_or("cell work overflow")?;
    if node_work > 400_000_000 || cell_work > 1_600_000_000 {
        return Err("fixture work limit".into());
    }
    let c = Conductivity {
        fiber: [1., 0., 0.],
        longitudinal_m2_s: 1.15e-4,
        transverse_m2_s: 1.5e-5,
    };
    let diffusion = DiffusionModel::new(
        &mesh,
        &vec![c; cell_count],
        None,
        Default::default(),
        || false,
    )?;
    if dt_ms / 1000. > diffusion.diffusion_step_limit_s() {
        return Err("diffusion time bound".into());
    }
    let tissue = TissueModel::new_with_variant(&diffusion, variant)?;
    let mut state =
        tissue.initial_state(&vec![CellState::default(); node_count], -40., None, || {
            false
        })?;
    let cell_source: Vec<_> = mesh
        .cells()
        .iter()
        .map(|ids| {
            if ids
                .iter()
                .all(|i| mesh.vertices_m()[*i as usize].x <= 0.0015 + 1e-14)
            {
                0.5
            } else {
                0.
            }
        })
        .collect();
    let pulse = tissue.project_cell_stimulus(&cell_source, cell_count, || false)?;
    let zero = vec![0.; node_count];
    let integral: f64 = pulse
        .iter()
        .zip(diffusion.lumped_volumes_m3())
        .map(|(s, m)| s * m)
        .sum();
    let expected_integral = 0.5 * 0.0015 * 0.001 * 0.001;
    if !integral.is_finite() || (integral - expected_integral).abs() > expected_integral * 1e-12 {
        return Err("stimulus integral mismatch".into());
    }
    let limits = WorkLimits {
        maximum_nodal_updates: node_count,
        maximum_cell_applications: cell_count,
    };
    let n = 2 * refinement;
    let idx = |i: usize, j: usize, k: usize| (i * (n + 1) + j) * (n + 1) + k;
    let mut probes = Vec::new();
    for i in [0, 6 * refinement, 12 * refinement] {
        for j in [0, refinement, 2 * refinement] {
            for k in [0, refinement, 2 * refinement] {
                probes.push(idx(i, j, k));
            }
        }
    }
    let mut trace = BufWriter::new(File::create(output.join("trace.csv.partial"))?);
    writeln!(
        trace,
        "probe_id,node_id,x_m,y_m,z_m,time_ms,voltage_mv,m,h,j,calcium,d,f,x1"
    )?;
    for step in 0..=steps {
        if step % sample_every == 0 {
            for (probe_id, &node_id) in probes.iter().enumerate() {
                let p = mesh.vertices_m()[node_id];
                let c = state.cells()[node_id];
                writeln!(
                    trace,
                    "{probe_id},{node_id},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                    p.x,
                    p.y,
                    p.z,
                    state.time_s() * 1000.,
                    c.voltage_mv,
                    c.m,
                    c.h,
                    c.j,
                    c.calcium,
                    c.d,
                    c.f,
                    c.x1
                )?;
            }
        }
        if step < steps {
            state = tissue.step(
                &state,
                dt_ms / 1000.,
                if step < pulse_steps { &pulse } else { &zero },
                limits,
                || false,
            )?;
        }
    }
    trace.flush()?;
    drop(trace);
    let mut activation = BufWriter::new(File::create(output.join("activation.csv.partial"))?);
    writeln!(activation, "node_id,x_m,y_m,z_m,activation_s")?;
    let mut activated = 0usize;
    for (i, (p, t)) in mesh
        .vertices_m()
        .iter()
        .zip(state.electrical().activation_times_s())
        .enumerate()
    {
        if let Some(t) = t {
            activated += 1;
            writeln!(
                activation,
                "{i},{:.17e},{:.17e},{:.17e},{t:.17e}",
                p.x, p.y, p.z
            )?;
        } else {
            writeln!(activation, "{i},{:.17e},{:.17e},{:.17e},", p.x, p.y, p.z)?;
        }
    }
    activation.flush()?;
    drop(activation);
    let mut source = BufWriter::new(File::create(output.join("stimulus.csv.partial"))?);
    writeln!(source, "node_id,x_m,y_m,z_m,source_ua_mm2,lumped_volume_m3")?;
    for (i, ((p, s), m)) in mesh
        .vertices_m()
        .iter()
        .zip(&pulse)
        .zip(diffusion.lumped_volumes_m3())
        .enumerate()
    {
        writeln!(
            source,
            "{i},{:.17e},{:.17e},{:.17e},{s:.17e},{m:.17e}",
            p.x, p.y, p.z
        )?;
    }
    source.flush()?;
    drop(source);
    for name in ["trace.csv", "activation.csv", "stimulus.csv"] {
        fs::rename(output.join(format!("{name}.partial")), output.join(name))?;
    }
    let manifest = format!(
        concat!(
            "{{\n  \"schema\": \"heart-br77-slab-traces-v1\",\n",
            "  \"status\": \"completed\",\n  \"mesh_fixture\": \"br77-slab-v1\",\n  \"equation_variant\": \"{}\",\n  \"refinement\": {},\n",
            "  \"nodes\": {},\n  \"tetrahedra\": {},\n  \"probes\": {},\n  \"samples_per_probe\": {},\n",
            "  \"time_step_ms\": {:.17e},\n  \"time_factor\": {},\n  \"steps\": {},\n  \"sample_period_ms\": 0.1,\n  \"end_time_ms\": 20.0,\n",
            "  \"pulse_duration_ms\": 1.0,\n  \"pulse_ua_mm2\": 0.5,\n  \"threshold_mv\": -40.0,\n",
            "  \"longitudinal_diffusion_m2_s\": 0.000115,\n  \"transverse_diffusion_m2_s\": 0.000015,\n",
            "  \"stimulus_projection\": \"cellwise_constant_lumped_volume\",\n",
            "  \"source_integral_ua_mm2_m3\": {:.17e},\n  \"activated_nodes\": {},\n",
            "  \"node_work\": {},\n  \"cell_work\": {},\n  \"external_solver_run\": false\n}}\n"
        ),
        variant_name,
        refinement,
        node_count,
        cell_count,
        probes.len(),
        steps / sample_every + 1,
        dt_ms,
        time_factor,
        steps,
        integral,
        activated,
        node_work,
        cell_work
    );
    fs::write(output.join("run.json.partial"), manifest)?;
    fs::rename(output.join("run.json.partial"), output.join("run.json"))?;
    println!(
        "completed Heart BR77 slab r{refinement}: {node_count} nodes, {activated} activated; no external solver run"
    );
    Ok(())
}
