//! Research-only periodic density-relaxed initialization from an archived seed.
use hemo_solver_3d::{DIRECTIONS, Q, WEIGHTS};
use rayon::prelude::*;
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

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

fn moments(f: &[f64]) -> Result<(f64, [f64; 3]), &'static str> {
    let mut rho = 0.;
    let mut momentum = [0.; 3];
    for (q, &value) in f.iter().enumerate() {
        if !value.is_finite() || value <= 0. {
            return Err("invalid population");
        }
        rho += value;
        for (axis, moment) in momentum.iter_mut().enumerate() {
            *moment += value * f64::from(DIRECTIONS[q][axis]);
        }
    }
    if !rho.is_finite() || rho <= 0. {
        return Err("invalid density");
    }
    Ok((rho, momentum))
}

fn run(
    input: &Path,
    n: usize,
    steps: usize,
    iterations: usize,
    duration: f64,
    adaptive: bool,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    if !((duration == 0.05
        && [(8, 23), (16, 91), (32, 363), (16, 182), (16, 364)].contains(&(n, steps)))
        || (duration == 0.04
            && [(12, 41), (24, 164), (48, 653), (24, 328), (24, 656)].contains(&(n, steps))))
        || !(iterations == 1 || iterations == 2 * n * n)
        || (adaptive && iterations != 2 * n * n)
    {
        return Err("unsupported initialization case".into());
    }
    let started = Instant::now();
    let expected = n * n * n * Q * 4;
    let mut bytes = Vec::with_capacity(expected + 1);
    File::open(input)?
        .take((expected + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != expected {
        return Err("incorrect input length".into());
    }
    let initial: Vec<f64> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|x| f64::from(f32::from_le_bytes(*x)))
        .collect();
    let mut target_velocity = Vec::with_capacity(n * n * n);
    let mut initial_mass = 0.;
    for cell in initial.as_chunks::<Q>().0 {
        let (rho, mom) = moments(cell)?;
        initial_mass += rho;
        target_velocity.push(mom.map(|x| x / rho));
    }
    let mean_target = initial_mass / (n * n * n) as f64;
    let h = 0.004 / n as f64;
    let dt = duration / steps as f64;
    let nu = 0.004 / 1060.;
    let omega = f64::from((1. / (0.5 + 3. * nu * dt / h.powi(2))) as f32);
    let rounded: [f64; Q] = std::array::from_fn(|q| f64::from(WEIGHTS[q]));
    let exact: [f64; Q] = std::array::from_fn(|q| {
        if q == 0 {
            1. / 3.
        } else if q <= 6 {
            1. / 18.
        } else {
            1. / 36.
        }
    });
    let mut old = initial.clone();
    let mut next = vec![0.; old.len()];
    let mut halfway = Vec::new();
    let mut checkpoint = if adaptive {
        initial.clone()
    } else {
        Vec::new()
    };
    let mut previous_checkpoint = if adaptive {
        initial.clone()
    } else {
        Vec::new()
    };
    let mut saved_checkpoint = Vec::new();
    let mut saved_previous_checkpoint = Vec::new();
    let mut checkpoint_ratios = Vec::new();
    let mut consecutive = 0usize;
    let mut iterations_completed = 0usize;
    let mut stop_reason = if adaptive { "fixed_fallback" } else { "fixed" };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build()?;
    for iteration in 0..iterations {
        pool.install(|| {
            next.par_chunks_mut(Q)
                .enumerate()
                .try_for_each(|(index, output)| {
                    let x = index % n;
                    let y = (index / n) % n;
                    let z = index / (n * n);
                    let mut f = [0.; Q];
                    for q in 0..Q {
                        let c = DIRECTIONS[q];
                        let sx = upstream(x, c[0], n);
                        let sy = upstream(y, c[1], n);
                        let sz = upstream(z, c[2], n);
                        f[q] = old[((sz * n + sy) * n + sx) * Q + q];
                    }
                    let (rho, momentum) = moments(&f)?;
                    let u = momentum.map(|x| x / rho);
                    let speed = u.iter().map(|x| x * x).sum::<f64>();
                    for q in 0..Q {
                        let cu = (0..3)
                            .map(|a| f64::from(DIRECTIONS[q][a]) * u[a])
                            .sum::<f64>();
                        let eq = rounded[q] * rho * (1. + 3. * cu + 4.5 * cu * cu - 1.5 * speed);
                        output[q] = f[q] + omega * (eq - f[q]);
                    }
                    Ok::<_, &'static str>(())
                })
        })?;
        let mut total = 0.;
        for cell in next.as_chunks::<Q>().0 {
            total += moments(cell)?.0;
        }
        let delta_rho = mean_target - total / (n * n * n) as f64;
        pool.install(|| {
            next.par_chunks_mut(Q)
                .enumerate()
                .try_for_each(|(index, cell)| {
                    let (rho, momentum) = moments(cell)?;
                    let rho_target = rho + delta_rho;
                    if rho_target <= 0. || !rho_target.is_finite() {
                        return Err("invalid projected density");
                    }
                    let delta_momentum = std::array::from_fn::<_, 3, _>(|a| {
                        rho_target * target_velocity[index][a] - momentum[a]
                    });
                    for q in 0..Q {
                        let dot = (0..3)
                            .map(|a| f64::from(DIRECTIONS[q][a]) * delta_momentum[a])
                            .sum::<f64>();
                        cell[q] += exact[q] * (delta_rho + 3. * dot);
                    }
                    moments(cell)?;
                    Ok::<_, &'static str>(())
                })
        })?;
        std::mem::swap(&mut old, &mut next);
        iterations_completed = iteration + 1;
        if !adaptive && iterations > 1 && iteration + 1 == iterations / 2 {
            halfway = old.clone();
        }
        if adaptive && iterations_completed.is_multiple_of(32) {
            let mut delta = 0.;
            let mut total_change = 0.;
            for ((&value, &before), &original) in old.iter().zip(&checkpoint).zip(&initial) {
                delta += (value - before).powi(2);
                total_change += (value - original).powi(2);
            }
            let ratio = if total_change.sqrt() > 1e-15 {
                Some(delta.sqrt() / total_change.sqrt())
            } else {
                None
            };
            checkpoint_ratios.push(json!({"iteration":iterations_completed,"ratio":ratio}));
            if ratio.is_some_and(|x| x <= 1e-5) {
                consecutive += 1;
            } else {
                consecutive = 0;
            }
            if consecutive >= 2 || iterations_completed == iterations {
                saved_checkpoint = checkpoint.clone();
                saved_previous_checkpoint = previous_checkpoint.clone();
                if consecutive >= 2 {
                    stop_reason = "converged";
                }
                break;
            }
            previous_checkpoint = checkpoint;
            checkpoint = old.clone();
        }
    }
    if !adaptive && iterations > 1 {
        let mut checkpoint = BufWriter::new(
            File::options()
                .create_new(true)
                .write(true)
                .open(out.join("halfway.f64"))?,
        );
        for value in &halfway {
            checkpoint.write_all(&value.to_le_bytes())?;
        }
        checkpoint.flush()?;
    }
    if adaptive {
        for (filename, values) in [
            ("checkpoint.f64", &saved_checkpoint),
            ("previous-checkpoint.f64", &saved_previous_checkpoint),
        ] {
            let mut file = BufWriter::new(
                File::options()
                    .create_new(true)
                    .write(true)
                    .open(out.join(filename))?,
            );
            for value in values {
                file.write_all(&value.to_le_bytes())?;
            }
            file.flush()?;
        }
    }
    let mut mass = 0.;
    let mut max_velocity_error = 0f64;
    let mut max_after_round = 0f64;
    let mut change = 0.;
    let mut half_change = 0.;
    let mut output64 = BufWriter::new(
        File::options()
            .create_new(true)
            .write(true)
            .open(out.join("final.f64"))?,
    );
    let mut output32 = BufWriter::new(
        File::options()
            .create_new(true)
            .write(true)
            .open(out.join("initial.f32"))?,
    );
    for (i, cell) in old.as_chunks::<Q>().0.iter().enumerate() {
        let (rho, mom) = moments(cell)?;
        mass += rho;
        let rounded_cell: [f64; Q] = std::array::from_fn(|q| f64::from(cell[q] as f32));
        let (rr, jj) = moments(&rounded_cell)?;
        for a in 0..3 {
            max_velocity_error =
                max_velocity_error.max((mom[a] / rho - target_velocity[i][a]).abs());
            max_after_round = max_after_round.max((jj[a] / rr - target_velocity[i][a]).abs());
        }
        for (q, &value) in cell.iter().enumerate() {
            let idx = i * Q + q;
            change += (value - initial[idx]).powi(2);
            if !adaptive && iterations > 1 {
                half_change += (value - halfway[idx]).powi(2);
            }
            output64.write_all(&value.to_le_bytes())?;
            output32.write_all(&(value as f32).to_le_bytes())?;
        }
    }
    output64.flush()?;
    output32.flush()?;
    let ratio = if !adaptive && iterations > 1 && change.sqrt() > 1e-15 {
        Some(half_change.sqrt() / change.sqrt())
    } else {
        None
    };
    let report = json!({"schema":"density-relaxed-seed-v1","n":n,"steps":steps,"duration_s":duration,"iterations":iterations,"iterations_completed":iterations_completed,"stop_reason":stop_reason,"checkpoint_ratios":checkpoint_ratios,"omega":omega,
      "relative_half_to_full":ratio,"max_velocity_error_before_round":max_velocity_error,"max_velocity_error_after_round":max_after_round,
      "relative_mean_mass_error":(mass/initial_mass-1.).abs(),"initial_mass":initial_mass,"final_mass":mass,
      "wall_s":started.elapsed().as_secs_f64(),"clinical_acceptance":false});
    serde_json::to_writer_pretty(
        File::options()
            .create_new(true)
            .write(true)
            .open(out.join("report.json"))?,
        &report,
    )?;
    println!("{}", serde_json::to_string(&report)?);
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if !(5..=7).contains(&args.len()) {
        return Err(
            "usage: density_relaxed_seed INPUT N STEPS ITERATIONS NEW_OUTPUT [DURATION] [adaptive]"
                .into(),
        );
    }
    let out = Path::new(&args[4]);
    let duration = if args.len() >= 6 {
        args[5].parse()?
    } else {
        0.05
    };
    let adaptive = if args.len() == 7 {
        if args[6] != "adaptive" {
            return Err("unsupported stop mode".into());
        }
        true
    } else {
        false
    };
    fs::create_dir(out)?;
    match run(
        Path::new(&args[0]),
        args[1].parse()?,
        args[2].parse()?,
        args[3].parse()?,
        duration,
        adaptive,
        out,
    ) {
        Ok(()) => Ok(()),
        Err(e) => {
            serde_json::to_writer_pretty(
                File::options()
                    .create_new(true)
                    .write(true)
                    .open(out.join("failure.json"))?,
                &json!({"status":"failed","error":e.to_string()}),
            )?;
            Err(e)
        }
    }
}
