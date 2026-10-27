//! Periodic or forced stationary-wall centered-population f32 research experiment.
use hemo_solver_3d::{DIRECTIONS, OPPOSITE, Q, WEIGHTS};
use rayon::prelude::*;
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

fn write_f64(p: &Path, xs: impl Iterator<Item = f64>) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(p)?);
    for x in xs {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn write_f32(p: &Path, xs: impl Iterator<Item = f32>) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(p)?);
    for x in xs {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn upstream(v: usize, c: i32, n: usize) -> usize {
    match c {
        1 => {
            if v == 0 {
                n - 1
            } else {
                v - 1
            }
        }
        -1 => {
            if v + 1 == n {
                0
            } else {
                v + 1
            }
        }
        _ => v,
    }
}
fn fluid(y: usize, z: usize, n: usize) -> bool {
    let dy = 2 * y as i64 + 1 - n as i64;
    let dz = 2 * z as i64 + 1 - n as i64;
    dy * dy + dz * dz < ((n / 2) * (n / 2)) as i64
}
fn moment(
    g: &[f32],
    offset: f32,
    acceleration: f32,
) -> Result<(f32, f32, [f32; 3], f32), &'static str> {
    let mut delta = offset;
    let mut momentum = [0f32; 3];
    for (q, &value) in g.iter().enumerate() {
        if !value.is_finite() {
            return Err("nonfinite population");
        }
        delta += value;
        for (m, &c) in momentum.iter_mut().zip(&DIRECTIONS[q]) {
            *m += value * c as f32;
        }
    }
    let rho = 1. + delta;
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err("invalid density");
    }
    let mut u = momentum.map(|x| x / rho);
    if acceleration != 0. {
        u[0] += acceleration * 0.5;
    }
    let speed = u.iter().map(|x| x * x).sum::<f32>();
    if !speed.is_finite() || speed >= 0.25 {
        return Err("invalid velocity");
    }
    Ok((rho, delta, u, speed))
}
fn physical(g: &[f32], acceleration: f32) -> Result<(f64, [f64; 3]), &'static str> {
    let mut rho = 0.;
    let mut momentum = [0.; 3];
    for (q, &value) in g.iter().enumerate() {
        let f = f64::from(value) + f64::from(WEIGHTS[q]);
        if !f.is_finite() {
            return Err("nonfinite population");
        }
        rho += f;
        for (m, &c) in momentum.iter_mut().zip(&DIRECTIONS[q]) {
            *m += f * f64::from(c);
        }
    }
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err("invalid density");
    }
    let mut velocity = momentum.map(|m| m / rho);
    if acceleration != 0. {
        velocity[0] += f64::from(acceleration) * 0.5;
    }
    Ok((rho, velocity))
}
fn run(
    input: &Path,
    n: usize,
    total: usize,
    steps: usize,
    t: f64,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let start = Instant::now();
    let wall = t == 0.2;
    let tube = t == 0.06;
    if !((tube && [(12, 62), (24, 245), (48, 979)].contains(&(n, total)))
        || (wall && [(8, 91), (16, 363), (32, 1450), (16, 726), (16, 1452)].contains(&(n, total)))
        || (t == 0.05
            && [(8, 23), (16, 91), (32, 363), (16, 182), (16, 364)].contains(&(n, total)))
        || (t == 0.04
            && [(12, 41), (24, 164), (48, 653), (24, 328), (24, 656)].contains(&(n, total))))
        || !(steps == 1 || steps == total)
    {
        return Err("unsupported configuration".into());
    }
    let expected = n * n * n * Q * 4;
    let mut bytes = Vec::with_capacity(expected + 1);
    File::open(input)?
        .take((expected + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != expected {
        return Err("input population length".into());
    }
    let values: Vec<_> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f32::from_le_bytes(*b))
        .collect();
    let mut old: Vec<_> = values
        .iter()
        .enumerate()
        .map(|(i, &f)| f - WEIGHTS[i % Q])
        .collect();
    for (i, &g) in old.iter().enumerate() {
        if f64::from(g) + f64::from(WEIGHTS[i % Q]) != f64::from(values[i]) {
            return Err("shifted input conversion not exact".into());
        }
    }
    let mut next = vec![0f32; old.len()];
    let dt = t / total as f64;
    let h = 0.004 / n as f64;
    let nu = 0.004 / 1060.;
    let tau = 0.5 + 3. * nu * dt / h.powi(2);
    let omega = (1. / tau) as f32;
    let acceleration = if wall || tube {
        ((100. / 1060.) * dt.powi(2) / h) as f32
    } else {
        0.
    };
    let offset = (WEIGHTS.iter().map(|&w| f64::from(w)).sum::<f64>() - 1.) as f32;
    let initial_mass = old
        .as_chunks::<Q>()
        .0
        .iter()
        .enumerate()
        .try_fold(0., |sum, (i, v)| {
            let y = (i / n) % n;
            let z = i / (n * n);
            Ok::<_, &str>(
                sum + if !tube || fluid(y, z, n) {
                    physical(v, acceleration)?.0
                } else {
                    0.
                },
            )
        })?;
    let mut peak = old
        .as_chunks::<Q>()
        .0
        .iter()
        .enumerate()
        .try_fold(0f32, |max, (i, v)| {
            let y = (i / n) % n;
            let z = i / (n * n);
            Ok::<_, &str>(if !tube || fluid(y, z, n) {
                max.max(moment(v, offset, acceleration)?.3)
            } else {
                max
            })
        })?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build()?;
    let setup_s = start.elapsed().as_secs_f64();
    let solve = Instant::now();
    for _ in 0..steps {
        let max = pool.install(|| {
            next.par_chunks_mut(Q)
                .enumerate()
                .try_fold(
                    || 0f32,
                    |peak, (idx, out)| {
                        let x = idx % n;
                        let y = (idx / n) % n;
                        let z = idx / (n * n);
                        if tube && !fluid(y, z, n) {
                            out.copy_from_slice(&old[idx * Q..(idx + 1) * Q]);
                            return Ok::<_, &'static str>(peak);
                        }
                        let mut g = [0f32; Q];
                        for q in 0..Q {
                            let c = DIRECTIONS[q];
                            let sy = upstream(y, c[1], n);
                            let sz = upstream(z, c[2], n);
                            let blocked = (wall
                                && ((y == 0 && c[1] == 1) || (y + 1 == n && c[1] == -1)))
                                || (tube && !fluid(sy, sz, n));
                            let source = if blocked {
                                idx * Q + OPPOSITE[q]
                            } else {
                                let sx = upstream(x, c[0], n);
                                ((sz * n + sy) * n + sx) * Q + q
                            };
                            g[q] = old[source];
                        }
                        let (rho, delta, u, speed) = moment(&g, offset, acceleration)?;
                        for q in 0..Q {
                            let c = DIRECTIONS[q];
                            let cu = c[0] as f32 * u[0] + c[1] as f32 * u[1] + c[2] as f32 * u[2];
                            let eq = WEIGHTS[q]
                                * (delta + rho * (3. * cu + 4.5 * cu * cu - 1.5 * speed));
                            let force = WEIGHTS[q]
                                * (1. - 0.5 * omega)
                                * rho
                                * acceleration
                                * (3. * (c[0] as f32 - u[0]) + 9. * cu * c[0] as f32);
                            let unforced = g[q] - omega * (g[q] - eq);
                            out[q] = if wall || tube {
                                unforced + force
                            } else {
                                unforced
                            };
                        }
                        let (_, _, _, speed) = moment(out, offset, acceleration)?;
                        Ok::<_, &'static str>(peak.max(speed))
                    },
                )
                .try_reduce(|| 0f32, |a, b| Ok(a.max(b)))
        })?;
        peak = peak.max(max);
        std::mem::swap(&mut old, &mut next);
    }
    let solve_s = solve.elapsed().as_secs_f64();
    let mut density = Vec::with_capacity(n * n * n);
    let mut velocity = Vec::with_capacity(n * n * n * 3);
    let mut mass = 0.;
    for (i, g) in old.as_chunks::<Q>().0.iter().enumerate() {
        let (rho, u) = physical(g, acceleration)?;
        let y = (i / n) % n;
        let z = i / (n * n);
        if !tube || fluid(y, z, n) {
            mass += rho;
        }
        density.push(rho * 1060.);
        velocity.extend(u.map(|x| x * h / dt));
    }
    write_f32(&out.join("shifted.f32"), old.iter().copied())?;
    write_f64(
        &out.join("trial.f64"),
        old.iter()
            .enumerate()
            .map(|(i, &g)| f64::from(g) + f64::from(WEIGHTS[i % Q])),
    )?;
    write_f64(&out.join("density.f64"), density.into_iter())?;
    write_f64(&out.join("velocity.f64"), velocity.into_iter())?;
    let r = json!({"schema":"hemo-shifted-f32-run-v1","n":n,"total_steps":total,"steps":steps,"duration_s":t,"spacing_m":h,"timestep_s":dt,
       "threads":4,"omega_f32":omega,"acceleration_f32":acceleration,"wall_y":wall,"circular_tube":tube,"weight_sum_offset_f32":offset,"initial_mass_lattice":initial_mass,"final_mass_lattice":mass,
       "relative_mass_drift":(mass/initial_mass-1.).abs(),"maximum_mach":(3.*f64::from(peak)).sqrt(),"setup_s":setup_s,"solve_s":solve_s,"wall_s":start.elapsed().as_secs_f64(),"clinical_acceptance":false});
    let f = File::options()
        .write(true)
        .create_new(true)
        .open(out.join("report.json"))?;
    serde_json::to_writer_pretty(f, &r)?;
    println!("{}", serde_json::to_string(&r)?);
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 6 {
        return Err(
            "usage: shifted_precision INPUT N TOTAL_STEPS RUN_STEPS DURATION NEW_OUTPUT".into(),
        );
    }
    let out = Path::new(&args[5]);
    fs::create_dir(out)?;
    match run(
        Path::new(&args[0]),
        args[1].parse()?,
        args[2].parse()?,
        args[3].parse()?,
        args[4].parse()?,
        out,
    ) {
        Ok(()) => Ok(()),
        Err(e) => {
            let f = File::options()
                .write(true)
                .create_new(true)
                .open(out.join("failure.json"))?;
            serde_json::to_writer_pretty(f, &json!({"status":"failed","error":e.to_string()}))?;
            Err(e)
        }
    }
}
