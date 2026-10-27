//! Isolated aligned pressure-plane experiment; not a coupled solver adapter.
use hemo_solver_3d::{DIRECTIONS, OPPOSITE, Q, WEIGHTS};
use rayon::prelude::*;
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};

const H: f64 = 0.004;
const RHO: f64 = 1060.;
const NU: f64 = 0.004 / RHO;

fn offset() -> f32 {
    (WEIGHTS.iter().map(|&w| f64::from(w)).sum::<f64>() - 1.) as f32
}
fn idx(x: usize, y: usize, z: usize, n: usize) -> usize {
    (z * n * n + y * n + x) * Q
}
fn eq(q: usize, delta: f32, u: [f32; 3]) -> f32 {
    let rho = 1. + delta;
    let c = DIRECTIONS[q];
    let cu = c[0] as f32 * u[0] + c[1] as f32 * u[1] + c[2] as f32 * u[2];
    let uu = u.iter().map(|v| v * v).sum::<f32>();
    WEIGHTS[q] * (delta + rho * (3. * cu + 4.5 * cu * cu - 1.5 * uu))
}
fn moment(g: &[f32]) -> Result<(f32, [f32; 3]), &'static str> {
    let mut delta = offset();
    let mut m = [0f32; 3];
    for (q, &v) in g.iter().enumerate() {
        if !v.is_finite() || f64::from(v) + f64::from(WEIGHTS[q]) <= 0. {
            return Err("invalid population");
        }
        delta += v;
        for (a, x) in m.iter_mut().enumerate() {
            *x += v * DIRECTIONS[q][a] as f32;
        }
    }
    let rho = 1. + delta;
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err("invalid density");
    }
    let u = m.map(|v| v / rho);
    if u.iter().any(|v| !v.is_finite()) || u.iter().map(|v| v * v).sum::<f32>() >= 0.25 {
        return Err("invalid velocity");
    }
    Ok((delta, u))
}
fn physical_mass(g: &[f32]) -> f64 {
    g.iter()
        .enumerate()
        .map(|(q, &v)| f64::from(v) + f64::from(WEIGHTS[q]))
        .sum()
}
fn next_z(z: usize, c: i32, n: usize) -> usize {
    ((z as i32 - c).rem_euclid(n as i32)) as usize
}
fn write(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut out = BufWriter::new(File::options().create_new(true).write(true).open(path)?);
    for v in values {
        out.write_all(&v.to_le_bytes())?;
    }
    out.flush()
}

#[derive(Clone, Copy, Default)]
struct Totals {
    left: f64,
    right: f64,
    collision: f64,
    max_u2: f32,
}
impl Totals {
    fn add(self, other: Self) -> Self {
        Self {
            left: self.left + other.left,
            right: self.right + other.right,
            collision: self.collision + other.collision,
            max_u2: self.max_u2.max(other.max_u2),
        }
    }
}

fn advance(
    old: &[f32],
    next: &mut [f32],
    n: usize,
    omega: f32,
    pressure_delta: f32,
) -> Result<Totals, &'static str> {
    let mut total = next
        .par_chunks_mut(Q)
        .enumerate()
        .try_fold(Totals::default, |mut totals, (cell, out)| {
            let x = cell % n;
            let y = (cell / n) % n;
            let z = cell / (n * n);
            if x == 0 || x + 1 == n {
                return Ok(totals);
            }
            let here = cell * Q;
            let mut g = [0f32; Q];
            for q in 0..Q {
                let [cx, cy, cz] = DIRECTIONS[q];
                let sy = y as i32 - cy;
                let blocked = sy < 0 || sy >= n as i32;
                let source = if blocked {
                    here + OPPOSITE[q]
                } else {
                    idx((x as i32 - cx) as usize, sy as usize, next_z(z, cz, n), n) + q
                };
                g[q] = old[source];
                if !blocked && ((x == 1 && cx == 1) || (x + 2 == n && cx == -1)) {
                    let f = f64::from(old[source]) + f64::from(WEIGHTS[q]);
                    if x == 1 {
                        totals.left += f;
                    } else {
                        totals.right += f;
                    }
                }
                let dy = y as i32 + cy;
                if (0..n as i32).contains(&dy) && ((x == 1 && cx == -1) || (x + 2 == n && cx == 1))
                {
                    let f = f64::from(old[here + q]) + f64::from(WEIGHTS[q]);
                    if x == 1 {
                        totals.left -= f;
                    } else {
                        totals.right -= f;
                    }
                }
            }
            let (delta, u) = moment(&g)?;
            for q in 0..Q {
                out[q] = g[q] - omega * (g[q] - eq(q, delta, u));
                totals.collision += f64::from(out[q]) - f64::from(g[q]);
            }
            let (_, u) = moment(out)?;
            totals.max_u2 = totals.max_u2.max(u.iter().map(|v| v * v).sum());
            Ok(totals)
        })
        .try_reduce(Totals::default, |a, b| Ok(a.add(b)))?;
    for z in 0..n {
        for y in 0..n {
            for (boundary, interior, delta) in
                [(0, 1, pressure_delta), (n - 1, n - 2, -pressure_delta)]
            {
                let at = idx(interior, y, z, n);
                let adjacent: Vec<f32> = next[at..at + Q].to_vec();
                let (inner_delta, u) = moment(&adjacent)?;
                let dst = idx(boundary, y, z, n);
                for q in 0..Q {
                    next[dst + q] = eq(q, delta, u) + adjacent[q] - eq(q, inner_delta, u);
                }
                let (_, boundary_velocity) = moment(&next[dst..dst + Q])?;
                total.max_u2 = total
                    .max_u2
                    .max(boundary_velocity.iter().map(|v| v * v).sum());
            }
        }
    }
    Ok(total)
}

fn run(
    n: usize,
    steps: usize,
    preflight: bool,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let allowed = [(8, 91), (16, 363), (32, 1450), (16, 726), (16, 1452)];
    if (preflight && (n != 8 || steps != 1)) || (!preflight && !allowed.contains(&(n, steps))) {
        return Err("unsupported case".into());
    }
    let start = Instant::now();
    let h = H / n as f64;
    let dt = if preflight {
        0.2 / 91.
    } else {
        0.2 / steps as f64
    };
    let omega = (1. / (0.5 + 3. * NU * dt / (h * h))) as f32;
    let cs2 = (h / dt).powi(2) / 3.;
    let p_in = 50. * (n - 1) as f64 * h;
    let p_delta = (p_in / (RHO * cs2)) as f32;
    let mut old = vec![0f32; n * n * n * Q];
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let phase = (x + 2 * y + 3 * z) as f32;
                let delta = if preflight {
                    p_delta * (1. - 2. * x as f32 / (n - 1) as f32) + 0.0001 * phase.sin()
                } else {
                    p_delta * (1. - 2. * x as f32 / (n - 1) as f32)
                };
                let u = if preflight {
                    [
                        0.002 * phase.sin(),
                        0.001 * phase.cos(),
                        0.0005 * (phase * 0.7).sin(),
                    ]
                } else {
                    [0.; 3]
                };
                for q in 0..Q {
                    old[idx(x, y, z, n) + q] = eq(q, delta, u);
                }
            }
        }
    }
    fs::create_dir(out)?;
    write(&out.join("initial.f32"), &old)?;
    let mass = |v: &[f32]| -> f64 {
        (0..n * n * n)
            .filter(|&i| i % n > 0 && i % n + 1 < n)
            .map(|i| physical_mass(&v[i * Q..(i + 1) * Q]))
            .sum()
    };
    let initial_mass = mass(&old);
    let mut next = vec![0f32; old.len()];
    let mut total = Totals::default();
    let mut last = Totals::default();
    for _ in 0..steps {
        last = advance(&old, &mut next, n, omega, p_delta)?;
        total = total.add(last);
        std::mem::swap(&mut old, &mut next);
    }
    let final_mass = mass(&old);
    write(&out.join("final.f32"), &old)?;
    let report = json!({"schema":"pressure-boundary-cpu-v1","n":n,"steps":steps,"preflight":preflight,
       "spacing_m":h,"timestep_s":dt,"duration_s":steps as f64*dt,"density_scale_kg_m3":RHO,
       "viscosity_m2_s":NU,"omega_f32":omega,"weight_offset_f32":offset(),"inlet_pressure_pa":p_in,
       "outlet_pressure_pa":-p_in,"boundary_density_delta_f32":p_delta,"plane_separation_m":(n-1) as f64*h,
       "interior_initial_mass_lattice":initial_mass,"interior_final_mass_lattice":final_mass,
       "inward_left_total_lattice":total.left,"inward_right_total_lattice":total.right,"collision_change_total_lattice":total.collision,
       "inward_left_last_lattice":last.left,"inward_right_last_lattice":last.right,"maximum_mach":f64::from(total.max_u2).sqrt()*3f64.sqrt(),
       "wall_s":start.elapsed().as_secs_f64(),"clinical_acceptance":false});
    let mut f = BufWriter::new(
        File::options()
            .create_new(true)
            .write(true)
            .open(out.join("report.json"))?,
    );
    serde_json::to_writer_pretty(&mut f, &report)?;
    f.write_all(b"\n")?;
    f.flush()?;
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().collect();
    if a.len() != 5 {
        return Err("usage: pressure_boundary_cpu N STEPS physical|preflight OUTPUT_DIR".into());
    }
    let n = a[1].parse()?;
    let steps = a[2].parse()?;
    let preflight = match a[3].as_str() {
        "preflight" => true,
        "physical" => false,
        _ => return Err("invalid mode".into()),
    };
    run(n, steps, preflight, Path::new(&a[4]))
}
