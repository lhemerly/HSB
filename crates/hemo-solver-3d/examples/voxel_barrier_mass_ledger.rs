//! Reconstruct streaming mass around each unchanged CPU voxel trial step.
use hemo_solver_3d::{
    Config, DIRECTIONS, OPPOSITE, Q, WEIGHTS,
    voxel::{Domain, VoxelState},
};
use std::{
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};
fn read_u32(path: &Path) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let b = fs::read(path)?;
    if b.len() % 4 != 0 {
        return Err("bad bytes".into());
    }
    Ok(b.chunks_exact(4)
        .map(|c| u32::from_le_bytes(c.try_into().unwrap()))
        .collect())
}
fn write_f32(path: &Path, v: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(OpenOptions::new().create_new(true).write(true).open(path)?);
    for x in v {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn mass(v: &[f32]) -> f64 {
    v.chunks_exact(Q)
        .map(|g| {
            g.iter()
                .zip(WEIGHTS)
                .map(|(&v, w)| f64::from(v) + f64::from(w))
                .sum::<f64>()
        })
        .sum()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args_os().skip(1).collect();
    if a.len() != 3 {
        return Err(
            "usage: voxel_barrier_mass_ledger INITIAL.f32 BARRIERS.u32 NEW_OUTPUT_DIR".into(),
        );
    }
    let dir = Path::new(&a[2]);
    fs::create_dir(dir)?;
    let start = Instant::now();
    let cfg = Config {
        dimensions: [4, 32, 4],
        spacing_m: 1. / 16.,
        timestep_s: 1. / 512.,
        density_kg_m3: 1.,
        dynamic_viscosity_pa_s: 0.1,
        acceleration_x_m_s2: 0.001,
        wall_y: false,
    };
    let bits = read_u32(Path::new(&a[1]))?;
    let input = read_u32(Path::new(&a[0]))?
        .into_iter()
        .map(f32::from_bits)
        .collect();
    let domain = Domain::new_with_blocked_links(cfg, vec![1; 512], bits.clone())?;
    let mut state = VoxelState::from_shifted(domain, input, 0)?;
    let mut f = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(dir.join("ledger.csv"))?,
    );
    writeln!(f, "step,before,streamed,after")?;
    for step in 0..6144 {
        let old = state.shifted_populations();
        let before = mass(old);
        let mut streamed = vec![0f32; 512 * Q];
        for z in 0..4 {
            for y in 0..32 {
                for x in 0..4 {
                    let i = (z * 32 + y) * 4 + x;
                    for (q, c) in DIRECTIONS.iter().enumerate() {
                        let sx = (x as i32 - c[0]).rem_euclid(4) as usize;
                        let sy = (y as i32 - c[1]).rem_euclid(32) as usize;
                        let sz = (z as i32 - c[2]).rem_euclid(4) as usize;
                        let j = (sz * 32 + sy) * 4 + sx;
                        streamed[i * Q + q] = if bits[i] & (1 << OPPOSITE[q]) != 0 {
                            old[i * Q + OPPOSITE[q]]
                        } else {
                            old[j * Q + q]
                        };
                    }
                }
            }
        }
        let stream_mass = mass(&streamed);
        let sampled = [0, 1, 1023, 3071, 6143].contains(&step);
        if sampled {
            write_f32(&dir.join(format!("{step:04}-before.f32")), old)?;
            write_f32(&dir.join(format!("{step:04}-stream.f32")), &streamed)?;
        }
        let trial = state.trial_cpu(1, || false)?;
        let next = trial.commit(hemo_solver_3d::Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_drift: 0.1,
        })?;
        let after = mass(next.shifted_populations());
        if sampled {
            write_f32(
                &dir.join(format!("{step:04}-after.f32")),
                next.shifted_populations(),
            )?;
        }
        writeln!(f, "{step},{before:.17},{stream_mass:.17},{after:.17}")?;
        state = next;
    }
    f.flush()?;
    write_f32(&dir.join("final.f32"), state.shifted_populations())?;
    println!(
        "{{\"steps\":{},\"wall_seconds\":{}}}",
        state.steps(),
        start.elapsed().as_secs_f64()
    );
    Ok(())
}
