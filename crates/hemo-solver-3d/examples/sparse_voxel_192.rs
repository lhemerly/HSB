//! Fixed closed-mask compact CPU feasibility run; no anatomical port flow.
use hemo_solver_3d::{
    Acceptance, Config, DIRECTIONS, OPPOSITE, Q,
    voxel::{
        CollisionMode,
        sparse::{SparseDomain, SparseState},
    },
};
use serde_json::json;
use std::{
    fs::{self, File, OpenOptions},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
fn read(p: &Path, limit: u64) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut b = Vec::new();
    File::open(p)?.take(limit + 1).read_to_end(&mut b)?;
    if b.len() as u64 > limit {
        return Err("input limit".into());
    }
    Ok(b)
}
fn writer(p: &Path) -> Result<BufWriter<File>, std::io::Error> {
    Ok(BufWriter::new(
        OpenOptions::new().write(true).create_new(true).open(p)?,
    ))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: sparse_voxel_192 GRID_DIR NEW_OUTPUT_DIR".into());
    }
    let input = Path::new(&args[0]);
    let out = Path::new(&args[1]);
    fs::create_dir(out)?;
    let n = 192usize;
    let start = Instant::now();
    let mask = read(&input.join("mask.u8"), 8_000_000)?;
    if mask.len() != n * n * n {
        return Err("mask shape".into());
    }
    let raw = read(&input.join("fluid.bin"), 32_000_000)?;
    if raw.len() % 8 != 0 {
        return Err("fluid record length".into());
    }
    let report: serde_json::Value =
        serde_json::from_slice(&read(&input.join("report.json"), 1_000_000)?)?;
    let h = report["spacing_m"].as_f64().ok_or("spacing")?;
    let nu = 0.004 / 1060.;
    let dt = 0.3 * h * h / (3. * nu);
    let cfg = Config {
        dimensions: [n; 3],
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mut bits = vec![0u32; mask.len()];
    let mut counts = [0usize; 5];
    for r in raw.chunks_exact(8) {
        let i = u32::from_le_bytes(r[..4].try_into()?) as usize;
        let d = [r[4] as i8, r[5] as i8, r[6] as i8];
        let class = r[7] as usize;
        if class >= 5 {
            return Err("fluid class".into());
        }
        counts[class] += 1;
        if class == 0 {
            continue;
        }
        if class == 4 {
            return Err("periodic fluid link".into());
        }
        if i >= mask.len() || mask[i] != 1 {
            return Err("fluid origin".into());
        }
        let q = DIRECTIONS
            .iter()
            .position(|v| *v == d.map(i32::from))
            .ok_or("direction")?;
        if q == 0 {
            return Err("zero direction".into());
        }
        let xyz = [i % n, i / n % n, i / (n * n)];
        let xyz2 = std::array::from_fn::<_, 3, _>(|j| xyz[j] as isize + isize::from(d[j]));
        if xyz2.iter().any(|&v| v < 0 || v >= n as isize) {
            return Err("outside grid".into());
        }
        let j = (xyz2[2] as usize * n + xyz2[1] as usize) * n + xyz2[0] as usize;
        if mask[j] != 1 {
            return Err("fluid target".into());
        }
        bits[i] |= 1 << q;
        bits[j] |= 1 << OPPOSITE[q];
    }
    if counts != [1681347, 59, 0, 0, 0] {
        return Err("unexpected frozen link counts".into());
    }
    let mut f = writer(&out.join("barriers.u32"))?;
    for &x in &bits {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()?;
    let construct = Instant::now();
    let domain = SparseDomain::new(cfg, &mask, Some(&bits), || false)?;
    let construct_seconds = construct.elapsed().as_secs_f64();
    let mut f = writer(&out.join("indices.u32"))?;
    for &x in domain.dense_indices() {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()?;
    let mut f = writer(&out.join("sources.u32"))?;
    for &x in domain.pull_sources() {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()?;
    let initial = SparseState::at_rest(domain.clone())?;
    let accept = Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 0.0001,
    };
    let mut runs = Vec::new();
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let name = if mode == CollisionMode::Legacy {
            "legacy"
        } else {
            "corrected"
        };
        let base = initial.clone().with_collision_mode(mode);
        let begin = Instant::now();
        let trial = base.trial_cpu(2, || false)?;
        let elapsed = begin.elapsed().as_secs_f64();
        let diag = *trial.diagnostics();
        let state = trial.commit(accept)?;
        let split = base
            .trial_cpu(1, || false)?
            .commit(accept)?
            .trial_cpu(1, || false)?
            .commit(accept)?;
        let same = state.shifted_populations() == split.shifted_populations();
        if !same {
            return Err("split mismatch".into());
        }
        for (suffix, s) in [("full", &state), ("split", &split)] {
            let mut f = writer(&out.join(format!("{name}-{suffix}.f32")))?;
            for &x in s.shifted_populations() {
                f.write_all(&x.to_le_bytes())?;
            }
            f.flush()?;
        }
        let fields = state.fields()?;
        if fields
            .iter()
            .any(|v| !v.density_kg_m3.is_finite() || v.velocity_m_s.iter().any(|x| !x.is_finite()))
        {
            return Err("nonfinite fields".into());
        }
        let mut f = writer(&out.join(format!("{name}-fields.f64")))?;
        for v in fields {
            f.write_all(&v.density_kg_m3.to_le_bytes())?;
            for x in v.velocity_m_s {
                f.write_all(&x.to_le_bytes())?;
            }
        }
        f.flush()?;
        runs.push(json!({"mode":name,"steps":state.steps(),"time_s":state.time_s(),"trial_seconds":elapsed,"split_equal":same,"maximum_mach":diag.maximum_mach,"relative_mass_drift":diag.final_mass_lattice/diag.initial_mass_lattice-1.,"initial_mass_lattice":diag.initial_mass_lattice,"final_mass_lattice":diag.final_mass_lattice,"maximum_density_departure":diag.maximum_density_departure}));
    }
    let result = json!({"schema":"sparse-voxel-192-v1","bounding_cells":mask.len(),"fluid_cells":domain.fluid_cells(),"population_count":domain.fluid_cells()*Q,"spacing_m":h,"timestep_s":dt,"density_kg_m3":1060.,"dynamic_viscosity_pa_s":0.004,"source_link_counts":counts,"construction_seconds":construct_seconds,"total_seconds":start.elapsed().as_secs_f64(),"runs":runs});
    serde_json::to_writer_pretty(writer(&out.join("report.json"))?, &result)?;
    println!(
        "fluid={} construction_s={} steps=2 both_modes=passed",
        domain.fluid_cells(),
        construct_seconds
    );
    Ok(())
}
