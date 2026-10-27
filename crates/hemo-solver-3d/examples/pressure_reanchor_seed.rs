//! Exploratory one-shot restoration of archived seed moments after relaxation.
use hemo_solver_3d::{DIRECTIONS, Q};
use serde_json::json;
use std::{
    fs::{self, File, OpenOptions},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
fn read(path: &Path, element: usize, count: usize) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let expected = element.checked_mul(count).ok_or("input size overflow")?;
    let mut bytes = Vec::with_capacity(expected);
    File::open(path)?
        .take(expected as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() != expected {
        return Err("input length".into());
    }
    Ok(bytes)
}
fn moments(f: &[f64]) -> (f64, [f64; 3]) {
    let mut rho = 0.;
    let mut m = [0.; 3];
    for (q, &x) in f.iter().enumerate() {
        rho += x;
        for (v, &c) in m.iter_mut().zip(&DIRECTIONS[q]) {
            *v += x * f64::from(c);
        }
    }
    (rho, m)
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args_os().skip(1).collect();
    if a.len() != 4 {
        return Err("usage: pressure_reanchor_seed ORIGINAL.f32 RELAXED.f64 N NEW_OUTPUT".into());
    }
    let n: usize = a[2].to_str().ok_or("grid")?.parse()?;
    if ![12usize, 24, 48].contains(&n) {
        return Err("unsupported grid".into());
    }
    let count = n * n * n * Q;
    let src = read(Path::new(&a[0]), 4, count)?;
    let relaxed = read(Path::new(&a[1]), 8, count)?;
    let out = Path::new(&a[3]);
    fs::create_dir(out)?;
    let start = Instant::now();
    let mut f64out = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(out.join("projected.f64"))?,
    );
    let mut f32out = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(out.join("initial.f32"))?,
    );
    let mut before = 0f64;
    let mut after = 0f64;
    let mut kinetic = 0f64;
    let mut valid = true;
    for (a, b) in src.chunks_exact(Q * 4).zip(relaxed.chunks_exact(Q * 8)) {
        let original: Vec<f64> = a
            .chunks_exact(4)
            .map(|v| f64::from(f32::from_le_bytes(v.try_into().unwrap())))
            .collect();
        let old: Vec<f64> = b
            .chunks_exact(8)
            .map(|v| f64::from_le_bytes(v.try_into().unwrap()))
            .collect();
        if original
            .iter()
            .chain(&old)
            .any(|v| !v.is_finite() || *v <= 0.)
        {
            return Err("invalid seed population".into());
        }
        let (tr, tj) = moments(&original);
        let (r, j) = moments(&old);
        if !tr.is_finite() || !r.is_finite() || tj.iter().chain(&j).any(|x| !x.is_finite()) {
            return Err("invalid seed moments".into());
        }
        let dr = tr - r;
        let dm = std::array::from_fn::<_, 3, _>(|i| tj[i] - j[i]);
        let mut projected = [0f64; Q];
        let mut rounded = [0f64; Q];
        for q in 0..Q {
            let w = if q == 0 {
                1. / 3.
            } else if q <= 6 {
                1. / 18.
            } else {
                1. / 36.
            };
            let dot = (0..3)
                .map(|k| f64::from(DIRECTIONS[q][k]) * dm[k])
                .sum::<f64>();
            projected[q] = old[q] + w * (dr + 3. * dot);
            let v = projected[q] as f32;
            rounded[q] = f64::from(v);
            valid &= projected[q].is_finite() && projected[q] > 0. && v.is_finite() && v > 0.;
            kinetic += (projected[q] - original[q]).powi(2);
            f64out.write_all(&projected[q].to_le_bytes())?;
            f32out.write_all(&v.to_le_bytes())?;
        }
        let (r0, j0) = moments(&projected);
        let (r1, j1) = moments(&rounded);
        before = before.max((r0 - tr).abs());
        after = after.max((r1 - tr).abs());
        for k in 0..3 {
            before = before.max((j0[k] - tj[k]).abs());
            after = after.max((j1[k] - tj[k]).abs());
        }
    }
    f64out.flush()?;
    f32out.flush()?;
    let passed = valid && before <= 1e-12 && after <= 2e-7 && kinetic.is_finite() && kinetic > 0.;
    let report = json!({"schema":"pressure-reanchor-seed-v1","n":n,"populations":count,"max_moment_error_f64":before,"max_moment_error_f32":after,"kinetic_population_difference_l2":kinetic.sqrt(),"positive_finite":valid,"passed":passed,"wall_seconds":start.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(out.join("report.json"))?,
        &report,
    )?;
    println!("{report}");
    if !passed {
        return Err("seed gate failed".into());
    }
    Ok(())
}
