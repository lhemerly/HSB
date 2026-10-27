//! Bounded f64 periodic or stationary-wall lattice research reference; not a clinical solver.
use hemo_solver_3d::{DIRECTIONS, OPPOSITE, Q, WEIGHTS};
use rayon::prelude::*;
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

fn save_f64(path: &Path, values: impl Iterator<Item = f64>) -> std::io::Result<()> {
    let mut file = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    for x in values {
        file.write_all(&x.to_le_bytes())?;
    }
    file.flush()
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
fn moment(values: &[f64], acceleration: f64) -> Result<(f64, [f64; 3], f64), &'static str> {
    let mut rho = 0.;
    let mut m = [0.; 3];
    for (q, &value) in values.iter().enumerate() {
        if !value.is_finite() {
            return Err("nonfinite population");
        }
        rho += value;
        for (j, &direction) in DIRECTIONS[q].iter().enumerate() {
            m[j] += value * f64::from(direction);
        }
    }
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err("invalid density");
    }
    let mut velocity = m.map(|v| v / rho);
    if acceleration != 0. {
        velocity[0] += acceleration * 0.5;
    }
    let speed2 = velocity.iter().map(|v| v * v).sum::<f64>();
    if !speed2.is_finite() || speed2 >= 0.25 {
        return Err("invalid velocity");
    }
    Ok((rho, velocity, speed2))
}
fn run(
    input: &Path,
    n: usize,
    total: usize,
    steps: usize,
    t: f64,
    mode: &str,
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
        || !["rounded", "exact"].contains(&mode)
    {
        return Err("unsupported reference configuration".into());
    }
    let expected = n * n * n * Q * 4;
    let mut bytes = Vec::with_capacity(expected + 1);
    File::open(input)?
        .take((expected + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != expected {
        return Err("input population length".into());
    }
    let mut old: Vec<f64> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f64::from(f32::from_le_bytes(*b)))
        .collect();
    let mut next = vec![0.; old.len()];
    let dt = t / total as f64;
    let h = 0.004 / n as f64;
    let nu = 0.004 / 1060.;
    let tau = 0.5 + 3. * nu * dt / h.powi(2);
    let omega = f64::from((1. / tau) as f32);
    let acceleration = if wall || tube {
        f64::from(((100. / 1060.) * dt.powi(2) / h) as f32)
    } else {
        0.
    };
    let weights: [f64; Q] = std::array::from_fn(|q| {
        if mode == "rounded" {
            f64::from(WEIGHTS[q])
        } else if q == 0 {
            1. / 3.
        } else if q <= 6 {
            1. / 18.
        } else {
            1. / 36.
        }
    });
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
                    moment(v, acceleration)?.0
                } else {
                    0.
                },
            )
        })?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build()?;
    let setup_s = start.elapsed().as_secs_f64();
    let solve = Instant::now();
    let mut peak = 0f64;
    for _ in 0..steps {
        let max = pool.install(|| {
            next.par_chunks_mut(Q)
                .enumerate()
                .try_fold(
                    || 0f64,
                    |peak, (idx, output)| {
                        let x = idx % n;
                        let y = (idx / n) % n;
                        let z = idx / (n * n);
                        if tube && !fluid(y, z, n) {
                            output.copy_from_slice(&old[idx * Q..(idx + 1) * Q]);
                            return Ok::<_, &'static str>(peak);
                        }
                        let mut f = [0.; Q];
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
                            f[q] = old[source];
                        }
                        let (rho, u, _) = moment(&f, acceleration)?;
                        let speed2 = u.iter().map(|v| v * v).sum::<f64>();
                        for q in 0..Q {
                            let c = DIRECTIONS[q];
                            let cu = (0..3).map(|j| f64::from(c[j]) * u[j]).sum::<f64>();
                            let eq =
                                weights[q] * rho * (1. + 3. * cu + 4.5 * cu * cu - 1.5 * speed2);
                            let unforced = f[q] - omega * (f[q] - eq);
                            let force = weights[q]
                                * (1. - 0.5 * omega)
                                * rho
                                * acceleration
                                * (3. * (f64::from(c[0]) - u[0]) + 9. * cu * f64::from(c[0]));
                            output[q] = if wall || tube {
                                unforced + force
                            } else {
                                unforced
                            };
                        }
                        let (_, _, speed) = moment(output, acceleration)?;
                        Ok::<_, &'static str>(peak.max(speed))
                    },
                )
                .try_reduce(|| 0f64, |a, b| Ok(a.max(b)))
        })?;
        peak = peak.max(max);
        std::mem::swap(&mut old, &mut next);
    }
    let solve_s = solve.elapsed().as_secs_f64();
    let mut densities = Vec::with_capacity(n * n * n);
    let mut velocities = Vec::with_capacity(n * n * n * 3);
    let mut mass = 0.;
    for (i, f) in old.as_chunks::<Q>().0.iter().enumerate() {
        let (rho, u, _) = moment(f, acceleration)?;
        let y = (i / n) % n;
        let z = i / (n * n);
        if !tube || fluid(y, z, n) {
            mass += rho;
        }
        densities.push(rho * 1060.);
        velocities.extend(u.map(|v| v * h / dt));
    }
    save_f64(&out.join("trial.f64"), old.into_iter())?;
    save_f64(&out.join("density.f64"), densities.into_iter())?;
    save_f64(&out.join("velocity.f64"), velocities.into_iter())?;
    let record = json!({"schema":"hemo-f64-precision-reference-run-v1","n":n,"total_steps":total,"steps":steps,"duration_s":t,
      "physical_time_s":steps as f64*dt,"timestep_s":dt,"spacing_m":h,"mode":mode,"threads":4,"precision":"f64",
      "omega_f32_widened":omega,"acceleration_f32_widened":acceleration,"wall_y":wall,"circular_tube":tube,"weights":weights,"initial_mass_lattice":initial_mass,"final_mass_lattice":mass,
      "relative_mass_drift":(mass/initial_mass-1.).abs(),"maximum_mach":(3.*peak).sqrt(),"setup_s":setup_s,"solve_s":solve_s,
      "wall_s":start.elapsed().as_secs_f64(),"clinical_acceptance":false});
    let file = File::options()
        .write(true)
        .create_new(true)
        .open(out.join("report.json"))?;
    serde_json::to_writer_pretty(file, &record)?;
    println!("{}", serde_json::to_string(&record)?);
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 7 {
        return Err("usage: precision_reference INPUT N TOTAL_STEPS RUN_STEPS DURATION rounded|exact NEW_OUTPUT".into());
    }
    let out = Path::new(&args[6]);
    fs::create_dir(out)?;
    match run(
        Path::new(&args[0]),
        args[1].parse()?,
        args[2].parse()?,
        args[3].parse()?,
        args[4].parse()?,
        &args[5],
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
