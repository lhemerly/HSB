//! Prescribed-pressure f32/f64 diagnostic, not an independent coupled solver.
use hemo_solver_3d::{
    Config, DIRECTIONS, OPPOSITE, Q, WEIGHTS,
    pressure_channel::{ChannelAcceptance, CollisionMode, PressureChannelState, PressureSample},
};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
const N: usize = 24;
const RHO: f64 = 1060.;
const HEIGHT: f64 = 0.0036;
fn index(x: usize, y: usize, z: usize) -> usize {
    (z * N * N + y * N + x) * Q
}
fn moments(g: &[f64]) -> Result<(f64, [f64; 3]), &'static str> {
    let mut d = WEIGHTS.iter().map(|&x| f64::from(x)).sum::<f64>() - 1.;
    let mut m = [0.; 3];
    for q in 0..Q {
        if !g[q].is_finite() || g[q] + f64::from(WEIGHTS[q]) <= 0. {
            return Err("invalid population");
        }
        d += g[q];
        for (axis, v) in m.iter_mut().enumerate() {
            *v += g[q] * f64::from(DIRECTIONS[q][axis]);
        }
    }
    let rho = 1. + d;
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err("invalid density");
    }
    let u = m.map(|x| x / rho);
    if u.iter().any(|x| !x.is_finite()) {
        return Err("invalid velocity");
    }
    Ok((d, u))
}
fn eq(q: usize, d: f64, u: [f64; 3]) -> f64 {
    let c = DIRECTIONS[q];
    let cu = (0..3).map(|a| f64::from(c[a]) * u[a]).sum::<f64>();
    let uu = u.iter().map(|x| x * x).sum::<f64>();
    f64::from(WEIGHTS[q]) * (d + (1. + d) * (3. * cu + 4.5 * cu * cu - 1.5 * uu))
}
fn mass(g: &[f64], scale: f64) -> f64 {
    let mut sum = 0.;
    for z in 0..N {
        for y in 0..N {
            for x in 1..N - 1 {
                let a = index(x, y, z);
                for q in 0..Q {
                    sum += g[a + q] + f64::from(WEIGHTS[q]);
                }
            }
        }
    }
    sum * scale
}
fn save_f64(path: &Path, data: &[f64]) -> std::io::Result<()> {
    let mut file = BufWriter::new(File::options().create_new(true).write(true).open(path)?);
    for x in data {
        file.write_all(&x.to_le_bytes())?;
    }
    file.flush()
}
fn save_f32(path: &Path, data: &[f32]) -> std::io::Result<()> {
    let mut file = BufWriter::new(File::options().create_new(true).write(true).open(path)?);
    for x in data {
        file.write_all(&x.to_le_bytes())?;
    }
    file.flush()
}
fn run(
    seed: &Path,
    history: &Path,
    steps: usize,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    if !matches!(steps, 492 | 984 | 1968) {
        return Err("unsupported steps".into());
    }
    let start = Instant::now();
    let h = HEIGHT / N as f64;
    let dt = 0.12 / steps as f64;
    let pscale = RHO * (h / dt).powi(2) / 3.;
    let mass_scale = RHO * h.powi(3);
    let omega = f64::from((1. / (0.5 + 3. * (0.004 / RHO) * dt / h.powi(2))) as f32);
    let mut bytes = Vec::new();
    File::open(seed)?
        .take((N * N * N * Q * 4 + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != N * N * N * Q * 4 {
        return Err("seed size".into());
    }
    let initial: Vec<f32> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|x| f32::from_le_bytes(*x))
        .collect();
    let report: Value = serde_json::from_reader(File::open(history)?)?;
    let records = report["records"].as_array().ok_or("history records")?;
    if records.len() != steps {
        return Err("history size".into());
    }
    let schedule: Vec<PressureSample> = records
        .iter()
        .map(|r| -> Result<_, &'static str> {
            let p = r["pressure_pa"].as_array().ok_or("history pressure")?;
            if p.len() != 2 {
                return Err("history pressure length");
            }
            Ok(PressureSample {
                inlet_pa: p[0].as_f64().ok_or("left pressure")?,
                outlet_pa: p[1].as_f64().ok_or("right pressure")?,
            })
        })
        .collect::<Result<_, _>>()?;
    fs::create_dir(out)?;
    let cfg = Config {
        dimensions: [N, N, N],
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: RHO,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let mut cpu = PressureChannelState::from_shifted(cfg, initial.clone(), 0)?
        .with_collision_mode(CollisionMode::RestMassCorrection);
    let mut single = Vec::with_capacity(steps);
    let f32_start = Instant::now();
    for (i, target) in schedule.iter().enumerate() {
        let trial = cpu.trial_cpu(&[*target], || false)?;
        let d = trial.diagnostics();
        let x = d.exchanges[0];
        single.push(json!({"step":i+1,"inlet_outward_mass_kg":x.inlet_outward_mass_kg,"outlet_outward_mass_kg":x.outlet_outward_mass_kg,"collision_mass_change_kg":x.collision_mass_change_kg,"channel_initial_mass_kg":d.initial_interior_mass_kg,"channel_final_mass_kg":d.final_interior_mass_kg,"channel_mass_residual_kg":d.mass_balance_residual_kg,"maximum_mach":d.maximum_mach}));
        cpu = trial.commit(ChannelAcceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        })?;
    }
    let f32_wall = f32_start.elapsed().as_secs_f64();
    save_f32(&out.join("final.f32"), cpu.shifted_populations())?;
    let mut old: Vec<f64> = initial.iter().map(|&x| f64::from(x)).collect();
    let mut next = vec![0.; old.len()];
    let initial_mass = mass(&old, mass_scale);
    let mut double = Vec::with_capacity(steps);
    let f64_start = Instant::now();
    for (step, target) in schedule.iter().enumerate() {
        let before = mass(&old, mass_scale);
        let (mut left, mut right, mut collision, mut mach) = (0., 0., 0., 0f64);
        for z in 0..N {
            for y in 0..N {
                for x in 1..N - 1 {
                    let at = index(x, y, z);
                    let mut g = [0.; Q];
                    for q in 0..Q {
                        let [cx, cy, cz] = DIRECTIONS[q];
                        let sy = y as i32 - cy;
                        let blocked = sy < 0 || sy >= N as i32;
                        let src = if blocked {
                            at + OPPOSITE[q]
                        } else {
                            index(
                                (x as i32 - cx) as usize,
                                sy as usize,
                                (z as i32 - cz).rem_euclid(N as i32) as usize,
                            ) + q
                        };
                        g[q] = old[src];
                        if !blocked && ((x == 1 && cx == 1) || (x + 2 == N && cx == -1)) {
                            let f = old[src] + f64::from(WEIGHTS[q]);
                            if x == 1 {
                                left += f;
                            } else {
                                right += f;
                            }
                        }
                        let dy = y as i32 + cy;
                        if (0..N as i32).contains(&dy)
                            && ((x == 1 && cx == -1) || (x + 2 == N && cx == 1))
                        {
                            let f = old[at + q] + f64::from(WEIGHTS[q]);
                            if x == 1 {
                                left -= f;
                            } else {
                                right -= f;
                            }
                        }
                    }
                    let (d, u) = moments(&g)?;
                    let mut correction = 0.;
                    let mut compensation = 0.;
                    for q in 0..Q {
                        next[at + q] = g[q] - omega * (g[q] - eq(q, d, u));
                        let y = (next[at + q] - g[q]) - compensation;
                        let t = correction + y;
                        compensation = (t - correction) - y;
                        correction = t;
                    }
                    next[at] -= correction;
                    for q in 0..Q {
                        collision += next[at + q] - g[q];
                    }
                    let (_, u1) = moments(&next[at..at + Q])?;
                    mach = mach.max((3. * u1.iter().map(|v| v * v).sum::<f64>()).sqrt());
                }
            }
        }
        for z in 0..N {
            for y in 0..N {
                for (boundary, inner, p) in
                    [(0, 1, target.inlet_pa), (N - 1, N - 2, target.outlet_pa)]
                {
                    let at = index(inner, y, z);
                    let (d, u) = moments(&next[at..at + Q])?;
                    let dst = index(boundary, y, z);
                    let p = f64::from((p / pscale) as f32);
                    for q in 0..Q {
                        next[dst + q] = eq(q, p, u) + next[at + q] - eq(q, d, u);
                    }
                    let (_, u1) = moments(&next[dst..dst + Q])?;
                    mach = mach.max((3. * u1.iter().map(|v| v * v).sum::<f64>()).sqrt());
                }
            }
        }
        let exchange = [-left * mass_scale, -right * mass_scale];
        let collision = collision * mass_scale;
        let after = mass(&next, mass_scale);
        let residual = after - before + exchange[0] + exchange[1] - collision;
        if !residual.is_finite() || residual.abs() / initial_mass > 1e-8 || mach > 0.15 {
            return Err(format!("f64 step {} mass or Mach", step + 1).into());
        }
        double.push(json!({"step":step+1,"inlet_outward_mass_kg":exchange[0],"outlet_outward_mass_kg":exchange[1],"collision_mass_change_kg":collision,"channel_initial_mass_kg":before,"channel_final_mass_kg":after,"channel_mass_residual_kg":residual,"maximum_mach":mach}));
        if step == 0 {
            save_f64(&out.join("first.f64"), &next)?;
        }
        std::mem::swap(&mut old, &mut next);
    }
    let f64_wall = f64_start.elapsed().as_secs_f64();
    save_f64(&out.join("final.f64"), &old)?;
    serde_json::to_writer_pretty(
        File::options()
            .write(true)
            .create_new(true)
            .open(out.join("report.json"))?,
        &json!({"schema":"pressure-channel-prescribed-precision-v1","n":N,"steps":steps,"h":h,"dt":dt,"density_kg_m3":RHO,"pressure_scale_pa":pscale,"mass_scale_kg":mass_scale,"omega_f32":omega,"initial_channel_mass_kg":initial_mass,"f32_wall_s":f32_wall,"f64_wall_s":f64_wall,"wall_s":start.elapsed().as_secs_f64(),"f32_records":single,"f64_records":double,"clinical_acceptance":false}),
    )?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().collect();
    if a.len() != 5 {
        return Err("usage: fixture SEED HISTORY STEPS OUTPUT".into());
    }
    run(
        Path::new(&a[1]),
        Path::new(&a[2]),
        a[3].parse()?,
        Path::new(&a[4]),
    )
}
