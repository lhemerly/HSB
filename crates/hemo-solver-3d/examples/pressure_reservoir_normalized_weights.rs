//! Normalized-weight f64 channel/reservoir diagnostic; not a production solver.
use hemo_solver_3d::{DIRECTIONS, OPPOSITE, Q, WEIGHTS};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    sync::OnceLock,
    time::Instant,
};

const N: usize = 16;
const RHO: f64 = 1060.;
const H: f64 = 0.004;
const C: f64 = 5e-7;
const V0: f64 = 1e-4;
fn index(x: usize, y: usize, z: usize) -> usize {
    ((z * N + y) * N + x) * Q
}
fn normalized_weights() -> &'static [f64; Q] {
    static W: OnceLock<[f64; Q]> = OnceLock::new();
    W.get_or_init(|| {
        let sum = WEIGHTS.iter().map(|&v| f64::from(v)).sum::<f64>();
        std::array::from_fn(|q| f64::from(WEIGHTS[q]) / sum)
    })
}
fn offset() -> f64 {
    normalized_weights().iter().sum::<f64>() - 1.
}
fn moments(g: &[f64]) -> Result<(f64, [f64; 3]), &'static str> {
    let mut d = offset();
    let mut m = [0.; 3];
    for q in 0..Q {
        if !g[q].is_finite() || g[q] + normalized_weights()[q] <= 0. {
            return Err("population");
        }
        d += g[q];
        for (a, v) in m.iter_mut().enumerate() {
            *v += g[q] * f64::from(DIRECTIONS[q][a]);
        }
    }
    let rho = 1. + d;
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err("density");
    }
    let u = m.map(|x| x / rho);
    if u.iter().any(|x| !x.is_finite()) {
        return Err("velocity");
    }
    Ok((d, u))
}
fn eq(q: usize, d: f64, u: [f64; 3]) -> f64 {
    let c = DIRECTIONS[q];
    let cu = (0..3).map(|a| f64::from(c[a]) * u[a]).sum::<f64>();
    let uu = u.iter().map(|x| x * x).sum::<f64>();
    normalized_weights()[q] * (d + (1. + d) * (3. * cu + 4.5 * cu * cu - 1.5 * uu))
}
fn mass(g: &[f64], mass_scale: f64) -> f64 {
    let mut sum = 0.;
    for z in 0..N {
        for y in 0..N {
            for x in 1..N - 1 {
                let a = index(x, y, z);
                for q in 0..Q {
                    sum += g[a + q] + normalized_weights()[q];
                }
            }
        }
    }
    sum * mass_scale
}
fn run(input: &Path, steps: usize, out: &Path) -> Result<(), Box<dyn std::error::Error>> {
    if ![363, 726, 1452].contains(&steps) {
        return Err("unsupported case".into());
    }
    let start = Instant::now();
    let h = H / N as f64;
    let dt = 0.2 / steps as f64;
    let mass_scale = RHO * h.powi(3);
    let pscale = RHO * (h / dt).powi(2) / 3.;
    let omega = (1. / (0.5 + 3. * (0.004 / RHO) * dt / h.powi(2))) as f32 as f64;
    let pin = 50. * (N - 1) as f64 * h;
    let mut volumes = [V0 + C * pin, V0 - C * pin];
    let mut bytes = Vec::new();
    File::open(input)?
        .take((N * N * N * Q * 4 + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != N * N * N * Q * 4 {
        return Err("initial size".into());
    }
    let mut old: Vec<f64> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f64::from(f32::from_le_bytes(*b)))
        .collect();
    let mut max_initial_change = 0f64;
    for (i, value) in old.iter_mut().enumerate() {
        let q = i % Q;
        let physical = *value + f64::from(WEIGHTS[q]);
        *value += f64::from(WEIGHTS[q]) - normalized_weights()[q];
        max_initial_change =
            max_initial_change.max((*value + normalized_weights()[q] - physical).abs());
    }
    if max_initial_change > 1e-15 {
        return Err("initial population translation".into());
    }
    let mut next = vec![0.; old.len()];
    let initial_total = mass(&old, mass_scale) + RHO * (volumes[0] + volumes[1]);
    let mut records = Vec::with_capacity(steps);
    for step in 0..steps {
        let before = mass(&old, mass_scale);
        let prev = volumes;
        let mut left = 0.;
        let mut right = 0.;
        let mut collision = 0.;
        let mut mach = 0f64;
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
                                ((z as i32 - cz).rem_euclid(N as i32)) as usize,
                            ) + q
                        };
                        g[q] = old[src];
                        if !blocked && ((x == 1 && cx == 1) || (x + 2 == N && cx == -1)) {
                            let f = old[src] + normalized_weights()[q];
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
                            let f = old[at + q] + normalized_weights()[q];
                            if x == 1 {
                                left -= f;
                            } else {
                                right -= f;
                            }
                        }
                    }
                    let (d, u) = moments(&g)?;
                    for q in 0..Q {
                        next[at + q] = g[q] - omega * (g[q] - eq(q, d, u));
                        collision += next[at + q] - g[q];
                    }
                    let (_, u1) = moments(&next[at..at + Q])?;
                    mach = mach.max((3. * u1.iter().map(|x| x * x).sum::<f64>()).sqrt());
                }
            }
        }
        let exchange = [-left * mass_scale, -right * mass_scale];
        for k in 0..2 {
            volumes[k] += exchange[k] / RHO;
            if !volumes[k].is_finite() || volumes[k] <= 0. {
                return Err("volume".into());
            }
        }
        let pressure = volumes.map(|v| (v - V0) / C);
        for z in 0..N {
            for y in 0..N {
                for (boundary, inner, k) in [(0, 1, 0), (N - 1, N - 2, 1)] {
                    let a = index(inner, y, z);
                    let (d, u) = moments(&next[a..a + Q])?;
                    let dest = index(boundary, y, z);
                    let target = (pressure[k] / pscale) as f32 as f64;
                    for q in 0..Q {
                        next[dest + q] = eq(q, target, u) + next[a + q] - eq(q, d, u);
                    }
                    let (_, u1) = moments(&next[dest..dest + Q])?;
                    mach = mach.max((3. * u1.iter().map(|x| x * x).sum::<f64>()).sqrt());
                }
            }
        }
        let after = mass(&next, mass_scale);
        let collision = collision * mass_scale;
        let residual =
            after - before + RHO * ((volumes[0] - prev[0]) + (volumes[1] - prev[1])) - collision;
        if !residual.is_finite() || residual.abs() / initial_total > 1e-9 || mach > 0.15 {
            return Err(format!("step {} mass or Mach", step + 1).into());
        }
        records.push(json!({"step":step+1,"time_s":(step+1) as f64*dt,"pressure_pa":pressure,"volume_m3":volumes,
            "inlet_outward_mass_kg":exchange[0],"outlet_outward_mass_kg":exchange[1],"collision_mass_change_kg":collision,
            "channel_initial_mass_kg":before,"channel_final_mass_kg":after,"global_mass_residual_kg":residual,"maximum_mach":mach}));
        std::mem::swap(&mut old, &mut next);
    }
    fs::create_dir(out)?;
    let mut f = BufWriter::new(
        File::options()
            .write(true)
            .create_new(true)
            .open(out.join("final.f64"))?,
    );
    for x in &old {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()?;
    serde_json::to_writer_pretty(
        File::options()
            .write(true)
            .create_new(true)
            .open(out.join("report.json"))?,
        &json!({"schema":"pressure-reservoir-normalized-weight-diagnostic-v1","n":N,"steps":steps,"dt":dt,"omega":omega,
          "initial_total_mass_kg":initial_total,"initial_max_physical_population_change":max_initial_change,
          "normalized_weight_sum":normalized_weights().iter().sum::<f64>(),"records":records,"wall_s":start.elapsed().as_secs_f64()}),
    )?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().collect();
    if a.len() != 4 {
        return Err("usage: pressure_reservoir_f64 INPUT STEPS OUTPUT".into());
    }
    run(Path::new(&a[1]), a[2].parse()?, Path::new(&a[3]))
}
