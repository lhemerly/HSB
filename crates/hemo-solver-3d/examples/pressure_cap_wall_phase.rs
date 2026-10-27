//! Aligned pressure-end N=16 cap and wall grid-phase control.
use hemo_solver_3d::{
    Config, DIRECTIONS, Q, WEIGHTS,
    voxel::sparse::{
        SparseDomain, SparseState,
        pressure::{
            Acceptance, BoundaryNode, PortPressure, PressureDomain, PressureState, gpu::PressureGpu,
        },
    },
};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};
const H: f64 = 0.004;
const L: f64 = 4. * H;
const RHO: f64 = 1060.;
const MU: f64 = 0.004;
const GRAD: f64 = 100.;
const T: f64 = 0.2;
#[derive(Default)]
struct Group {
    ports: BTreeSet<u32>,
    incident: Vec<(u32, usize, u32)>,
}
fn coords(i: usize, d: [usize; 3]) -> [usize; 3] {
    [i % d[0], i / d[0] % d[1], i / (d[0] * d[1])]
}
fn index(p: [usize; 3], d: [usize; 3]) -> usize {
    (p[2] * d[1] + p[1]) * d[0] + p[0]
}
fn physical(i: usize, d: [usize; 3], h: f64, c: f64, s: f64, phase: [f64; 2]) -> [f64; 2] {
    let p = coords(i, d);
    let x = (p[0] as f64 + 0.5 - d[0] as f64 / 2. + phase[0]) * h;
    let y = (p[1] as f64 + 0.5 - d[1] as f64 / 2. + phase[1]) * h;
    [x * c + y * s + L / 2., -x * s + y * c + H / 2.]
}
// Return cap 1/2, 0 for wall, 3 for ambiguous corner ties.
fn exit_label(a: [f64; 2], b: [f64; 2]) -> u32 {
    let mut hits = Vec::new();
    for (v, d, max, low, high) in [(a[0], b[0] - a[0], L, 1, 2), (a[1], b[1] - a[1], H, 0, 0)] {
        if d < 0. && v + d <= 0. {
            hits.push((-v / d, low));
        }
        if d > 0. && v + d >= max {
            hits.push(((max - v) / d, high));
        }
    }
    hits.sort_by(|x, y| x.0.total_cmp(&y.0));
    if hits.is_empty() {
        return 3;
    }
    if hits.len() > 1 && (hits[0].0 - hits[1].0).abs() <= 1e-10 {
        return 3;
    }
    hits[0].1
}
fn writer(p: &Path) -> Result<BufWriter<std::fs::File>, std::io::Error> {
    Ok(BufWriter::new(
        OpenOptions::new().write(true).create_new(true).open(p)?,
    ))
}
fn u32s(p: &Path, x: &[u32]) -> Result<(), std::io::Error> {
    let mut f = writer(p)?;
    for v in x {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()
}
fn f32s(p: &Path, x: &[f32]) -> Result<(), std::io::Error> {
    let mut f = writer(p)?;
    for v in x {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()
}
fn advance(
    state: &PressureState,
    schedule: &[Vec<PortPressure>],
    gpu: Option<&PressureGpu>,
) -> Result<(PressureState, Value), Box<dyn std::error::Error>> {
    let begin = Instant::now();
    let (trial, timing) = if let Some(g) = gpu {
        let (t, x) = g.trial(state, schedule, || false)?;
        (t, Some(x))
    } else {
        (state.trial_cpu(schedule, || false)?, None)
    };
    let diag = trial.diagnostics().clone();
    let out = trial.commit(Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    })?;
    let exchanges:Vec<_>=diag.exchanges.iter().map(|e|json!({"end_time_s":e.end_time_s,"ports":e.ports.iter().map(|p|json!({"port_id":p.port_id,"outward_mass_kg":p.outward_mass_kg})).collect::<Vec<_>>(),"collision_mass_change_kg":e.collision_mass_change_kg})).collect();
    let timing=timing.map(|t|json!({"setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,"readback_s":t.readback_seconds,"device_s":t.device_seconds,"allocated_buffer_bytes":t.allocated_buffer_bytes}));
    Ok((
        out,
        json!({"initial_interior_mass_kg":diag.initial_interior_mass_kg,"final_interior_mass_kg":diag.final_interior_mass_kg,"mass_balance_residual_kg":diag.mass_balance_residual_kg,"maximum_mach":diag.maximum_mach,"exchanges":exchanges,"wall_s":begin.elapsed().as_secs_f64(),"gpu":timing}),
    ))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 5 {
        return Err(
            "usage: pressure_cap_wall_phase 0|0.17 0|-0.23 1|2|4 cpu|vulkan NEW_DIR".into(),
        );
    }
    let px: f64 = args[0].to_str().ok_or("phase x")?.parse()?;
    let py: f64 = args[1].to_str().ok_or("phase y")?.parse()?;
    let phase = [px, py];
    let policy = "fractional";
    let n: usize = 16;
    let time_factor: usize = args[2].to_str().ok_or("time factor")?.parse()?;
    let backend = args[3].to_str().ok_or("backend")?;
    if ![0., 0.17].contains(&px)
        || ![0., -0.23].contains(&py)
        || ![1, 2, 4].contains(&time_factor)
        || !["cpu", "vulkan"].contains(&backend)
    {
        return Err("undeclared configuration".into());
    }
    let out = Path::new(&args[4]);
    fs::create_dir(out)?;
    let start = Instant::now();
    let steps = match n {
        8 => 91,
        16 => 363,
        _ => 1450,
    };
    let steps = steps * time_factor;
    let h = H / n as f64;
    let dt = T / steps as f64;
    let (c, s) = (1., 0.);
    let d = [
        ((L * c + H * s) / h).ceil() as usize + 8,
        ((L * s + H * c) / h).ceil() as usize + 8,
        4,
    ];
    let count = d.iter().product();
    let mut original = vec![0u8; count];
    for (i, v) in original.iter_mut().enumerate() {
        let [x, y] = physical(i, d, h, c, s, phase);
        if x > 0. && x < L && y > 0. && y < H {
            *v = 1;
        }
    }
    let mut groups: BTreeMap<usize, Group> = BTreeMap::new();
    for (i, &v) in original.iter().enumerate() {
        if v == 0 {
            continue;
        }
        let p = coords(i, d);
        let a = physical(i, d, h, c, s, phase);
        for (q, &dir) in DIRECTIONS.iter().enumerate().skip(1) {
            let xx = p[0] as i32 + dir[0];
            let yy = p[1] as i32 + dir[1];
            if xx < 0 || yy < 0 || xx >= d[0] as i32 || yy >= d[1] as i32 {
                return Err("fluid lacks xy collar".into());
            }
            let j = index(
                [
                    xx as usize,
                    yy as usize,
                    (p[2] as i32 + dir[2]).rem_euclid(d[2] as i32) as usize,
                ],
                d,
            );
            if original[j] != 0 {
                continue;
            }
            let label = exit_label(a, physical(j, d, h, c, s, phase));
            let g = groups.entry(j).or_default();
            if label == 1 || label == 2 {
                g.ports.insert(label);
            }
            g.incident.push((i as u32, q, label));
        }
    }
    let mut mask = original.clone();
    let mut nodes = Vec::new();
    let mut reasons: BTreeMap<&str, usize> = BTreeMap::new();
    for (j, g) in &groups {
        if g.ports.is_empty() {
            continue;
        }
        let axes: Vec<_> = g
            .incident
            .iter()
            .filter(|(_, q, _)| DIRECTIONS[*q].iter().map(|x| x.abs()).sum::<i32>() == 1)
            .collect();
        let diagonals: Vec<_> = g
            .incident
            .iter()
            .filter(|(_, q, _)| {
                let d = DIRECTIONS[*q];
                d[0].abs() == 1 && d[1].abs() == 1 && d[2] == 0
            })
            .collect();
        let reason = if g.ports.len() != 1 {
            "multiple_ports"
        } else if g
            .incident
            .iter()
            .any(|(_, _, label)| !g.ports.contains(label))
        {
            "mixed_or_ambiguous"
        } else if axes.is_empty() && diagonals.is_empty() {
            "no_supported_neighbor"
        } else if axes.is_empty() {
            "admitted_diagonal"
        } else if axes.len() > 1 {
            "admitted_multi_axis"
        } else {
            "admitted"
        };
        *reasons.entry(reason).or_default() += 1;
        if reason == "admitted" || reason == "admitted_multi_axis" || reason == "admitted_diagonal"
        {
            let candidates = if axes.is_empty() { &diagonals } else { &axes };
            let chosen = candidates
                .iter()
                .max_by(|a, b| {
                    let score = |q: usize| {
                        let direction = DIRECTIONS[q];
                        let length = f64::from(direction.iter().map(|v| v * v).sum::<i32>()).sqrt();
                        (f64::from(direction[0]) * c + f64::from(direction[1]) * s).abs() / length
                    };
                    score(a.1)
                        .total_cmp(&score(b.1))
                        .then_with(|| b.0.cmp(&a.0))
                })
                .expect("at least one axis");
            mask[*j] = 1;
            nodes.push(BoundaryNode {
                dense_index: *j as u32,
                adjacent_interior_dense_index: chosen.0,
                port_id: *g.ports.first().unwrap(),
            });
        }
    }
    let cfg = Config {
        dimensions: d,
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: RHO,
        dynamic_viscosity_pa_s: MU,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let base = SparseDomain::new(cfg, &mask, None, || false)?;
    let mut true_fractions = Vec::with_capacity(nodes.len());
    let mut effective_fractions = Vec::with_capacity(nodes.len());
    for node in &nodes {
        let interior = physical(
            node.adjacent_interior_dense_index as usize,
            d,
            h,
            c,
            s,
            phase,
        )[0];
        let ghost = physical(node.dense_index as usize, d, h, c, s, phase)[0];
        let cap = if node.port_id == 1 { 0. } else { L };
        let fraction = (cap - interior) / (ghost - interior);
        if !(fraction.is_finite() && 0. < fraction && fraction <= 1.) {
            return Err("invalid geometric cap fraction".into());
        }
        true_fractions.push(fraction);
        effective_fractions.push(if policy == "fractional" {
            fraction.max(0.25)
        } else {
            1.
        });
    }
    let domain = PressureDomain::new_with_experimental_fractions(
        base.clone(),
        &nodes,
        &[1, 2],
        &effective_fractions,
        || false,
    )?;
    let pressure_scale = RHO * (h / dt).powi(2) / 3.;
    let mut seed = Vec::with_capacity(base.fluid_cells() * Q);
    for &i in base.dense_indices() {
        let [x, _] = physical(i as usize, d, h, c, s, phase);
        let delta = (GRAD * (L / 2. - x) / pressure_scale) as f32;
        for &w in &WEIGHTS {
            seed.push(w * delta);
        }
    }
    let state = PressureState::new(domain, SparseState::from_shifted(base, seed, 0)?)?;
    {
        let mut f = writer(&out.join("original.u8"))?;
        f.write_all(&original)?;
        f.flush()?;
        let mut f = writer(&out.join("mask.u8"))?;
        f.write_all(&mask)?;
        f.flush()?;
    }
    let mut ns = Vec::new();
    for v in &nodes {
        ns.extend([v.dense_index, v.adjacent_interior_dense_index, v.port_id]);
    }
    u32s(&out.join("nodes.u32"), &ns)?;
    let mut fraction_file = writer(&out.join("fractions.f64"))?;
    for (actual, effective) in true_fractions.iter().zip(&effective_fractions) {
        fraction_file.write_all(&actual.to_le_bytes())?;
        fraction_file.write_all(&effective.to_le_bytes())?;
    }
    fraction_file.flush()?;
    u32s(
        &out.join("indices.u32"),
        state.sparse().domain().dense_indices(),
    )?;
    u32s(
        &out.join("sources.u32"),
        state.sparse().domain().pull_sources(),
    )?;
    f32s(
        &out.join("initial.f32"),
        state.sparse().shifted_populations(),
    )?;
    let gpu = if backend == "vulkan" {
        Some(PressureGpu::new_vulkan()?)
    } else {
        None
    };
    let id=gpu.as_ref().map(|g|{let x=g.identity();json!({"name":x.name,"backend":x.backend,"device_type":x.device_type,"driver":x.driver,"driver_info":x.driver_info,"timestamp_queries":x.timestamp_queries})});
    let row = vec![
        PortPressure {
            port_id: 1,
            gauge_pa: GRAD * L / 2.,
        },
        PortPressure {
            port_id: 2,
            gauge_pa: -GRAD * L / 2.,
        },
    ];
    let schedule = vec![row; steps];
    let (one, one_r) = advance(&state, &schedule[..1], gpu.as_ref())?;
    let (two, two_r) = advance(&one, &schedule[1..2], gpu.as_ref())?;
    let (full, full_r) = advance(&state, &schedule, gpu.as_ref())?;
    for (name, st) in [("one", &one), ("two", &two), ("final", &full)] {
        f32s(
            &out.join(format!("{name}.f32")),
            st.sparse().shifted_populations(),
        )?;
    }
    let mut f = writer(&out.join("fields.f64"))?;
    for v in full.sparse().fields()? {
        f.write_all(&v.density_kg_m3.to_le_bytes())?;
        for a in v.velocity_m_s {
            f.write_all(&a.to_le_bytes())?;
        }
    }
    f.flush()?;
    let report = json!({"schema":"pressure-cap-wall-phase-v1","orientation":"aligned","policy":policy,"time_factor":time_factor,"phase_x_h":px,"phase_y_h":py,"backend":backend,"mode":"legacy","n":n,"dimensions":d,"spacing_m":h,"timestep_s":dt,"density_kg_m3":RHO,"viscosity_pa_s":MU,"length_m":L,"width_m":H,"gradient_pa_per_m":GRAD,"cos":c,"sin":s,"duration_s":T,"steps":steps,"ports":[1,2],"pressure_pa":[GRAD*L/2.,-GRAD*L/2.],"original_fluid_cells":original.iter().filter(|&&x|x==1).count(),"fluid_cells":state.sparse().domain().fluid_cells(),"node_count":nodes.len(),"clamped_nodes":if policy=="fractional" { true_fractions.iter().filter(|&&x|x<0.25).count() } else { 0 },"below_floor_nodes":true_fractions.iter().filter(|&&x|x<0.25).count(),"minimum_true_fraction":true_fractions.iter().copied().fold(f64::INFINITY,f64::min),"candidate_reasons":reasons,"identity":id,"one":one_r,"two":two_r,"full":full_r,"wall_s":start.elapsed().as_secs_f64()});
    let mut f = writer(&out.join("report.json"))?;
    serde_json::to_writer_pretty(&mut f, &report)?;
    f.write_all(b"\n")?;
    f.flush()?;
    println!("{} {} {} nodes={} done", policy, n, backend, nodes.len());
    Ok(())
}
