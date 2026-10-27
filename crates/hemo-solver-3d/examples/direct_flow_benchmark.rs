//! Execute one bounded synthetic case; no inputs from patients or prior fits.
#[cfg(feature = "gpu")]
use hemo_solver_3d::gpu::GpuSolver;
use hemo_solver_3d::{Acceptance, Config, DIRECTIONS, Q, State, WEIGHTS};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};

fn write_f32(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    for value in values {
        f.write_all(&value.to_le_bytes())?;
    }
    f.flush()
}
fn write_f64(path: &Path, values: impl Iterator<Item = f64>) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    for value in values {
        f.write_all(&value.to_le_bytes())?;
    }
    f.flush()
}
fn report(path: &Path, value: &Value) -> std::io::Result<()> {
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)?;
    serde_json::to_writer_pretty(file, value)?;
    Ok(())
}

fn execute(
    case: &str,
    n: usize,
    steps: usize,
    backend: &str,
    out: &Path,
) -> Result<Value, Box<dyn std::error::Error>> {
    let total = Instant::now();
    let holdout = matches!(case, "holdout-control" | "holdout-continuity");
    if !matches!(case, "channel" | "shear" | "nonuniform" | "beltrami") && !holdout
        || !(if holdout {
            [12, 24, 48].contains(&n)
        } else {
            [8, 16, 32].contains(&n)
        })
        || !matches!(backend, "cpu" | "vulkan")
        || steps == 0
        || (case == "nonuniform" && (n != 8 || steps != 1))
    {
        return Err("unsupported benchmark parameters".into());
    }
    let interval = match case {
        "channel" => 0.2 / (steps as f64),
        "shear" | "beltrami" => 0.05 / (steps as f64),
        "holdout-control" | "holdout-continuity" => 0.04 / (steps as f64),
        _ => 0.2 / 91.,
    };
    let config = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / (n as f64),
        timestep_s: interval,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: if matches!(case, "shear" | "beltrami") || holdout {
            0.
        } else {
            100. / 1060.
        },
        wall_y: !(matches!(case, "shear" | "beltrami") || holdout),
    };
    let begin = Instant::now();
    let mut density = Vec::with_capacity(n * n * n);
    let mut velocity = Vec::with_capacity(n * n * n);
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let angles =
                    [x, y, z].map(|v| 2. * std::f64::consts::PI * (v as f64 + 0.5) / (n as f64));
                let v = match case {
                    "shear" => [0.01 * angles[1].sin() * angles[2].sin(), 0., 0.],
                    "beltrami" | "holdout-control" | "holdout-continuity" => [
                        (if holdout { 0.006 } else { 0.005 }) * (angles[2].sin() + angles[1].cos()),
                        (if holdout { 0.006 } else { 0.005 }) * (angles[0].sin() + angles[2].cos()),
                        (if holdout { 0.006 } else { 0.005 }) * (angles[1].sin() + angles[0].cos()),
                    ],
                    "nonuniform" => [
                        0.001 * angles[1].sin(),
                        0.0008 * angles[2].cos(),
                        0.0005 * angles[0].sin(),
                    ],
                    _ => [0., 0., 0.],
                };
                let rho = match case {
                    "nonuniform" => 1. + 0.002 * (angles[0] + 2. * angles[1] - angles[2]).sin(),
                    "beltrami" | "holdout-control" | "holdout-continuity" => {
                        let amplitude: f64 = if holdout { 0.006 } else { 0.005 };
                        1. - 1.5
                            * (config.timestep_s / config.spacing_m).powi(2)
                            * (v.iter().map(|x| x * x).sum::<f64>() - 3. * amplitude.powi(2))
                    }
                    _ => 1.,
                };
                density.push(rho);
                velocity.push(v);
            }
        }
    }
    let equilibrium = State::initialize(config.clone(), &density, &velocity)?;
    let initial = if case == "holdout-continuity" {
        let mut populations = equilibrium.populations().to_vec();
        let wave = 2. * std::f64::consts::PI / 0.004;
        let scale = config.timestep_s / config.spacing_m;
        let viscosity = config.dynamic_viscosity_pa_s / config.density_kg_m3;
        for z in 0..n {
            for y in 0..n {
                for x in 0..n {
                    let index = (z * n + y) * n + x;
                    let [ax, ay, az] =
                        [x, y, z].map(|i| 2. * std::f64::consts::PI * (i as f64 + 0.5) / n as f64);
                    let a = 0.006 * wave;
                    let gradient = [
                        [0., -a * ay.sin(), a * az.cos()],
                        [a * ax.cos(), 0., -a * az.sin()],
                        [-a * ax.sin(), a * ay.cos(), 0.],
                    ];
                    let grad_rho = std::array::from_fn::<_, 3, _>(|j| {
                        -3. * scale.powi(2)
                            * (0..3)
                                .map(|i| velocity[index][i] * gradient[i][j])
                                .sum::<f64>()
                    });
                    let correction = grad_rho.map(|v| -viscosity * v / density[index]);
                    for q in 0..Q {
                        let dot = (0..3)
                            .map(|axis| DIRECTIONS[q][axis] as f64 * correction[axis])
                            .sum::<f64>();
                        let increment = 3. * f64::from(WEIGHTS[q]) * density[index] * scale * dot;
                        populations[index * Q + q] =
                            (f64::from(populations[index * Q + q]) + increment) as f32;
                    }
                }
            }
        }
        State::from_populations(config.clone(), populations, 0)?
    } else {
        equilibrium
    };
    let initial_setup = begin.elapsed().as_secs_f64();
    write_f32(&out.join("initial.f32"), initial.populations())?;
    let (trial, identity, timings) = if backend == "cpu" {
        let solve = Instant::now();
        let trial = initial.trial_cpu(steps, || false)?;
        (
            trial,
            json!({"kind":"CPU", "threads":4, "precision":"f32"}),
            json!({"solver_setup_s":0.,"input_setup_s":0.,"solve_s":solve.elapsed().as_secs_f64(),
                "readback_s":0.,"device_s":null,"allocated_gpu_buffer_bytes":0}),
        )
    } else {
        #[cfg(not(feature = "gpu"))]
        return Err("Vulkan support was not enabled at build time".into());
        #[cfg(feature = "gpu")]
        {
            let setup = Instant::now();
            let gpu = GpuSolver::new_vulkan()?;
            let solver_setup = setup.elapsed().as_secs_f64();
            let i = gpu.identity().clone();
            let (trial, t) = gpu.trial(&initial, steps, || false)?;
            (
                trial,
                json!({"kind":"hardware GPU", "threads":null, "precision":"f32", "name":i.name,
                    "api":i.backend,"device_type":i.device_type,"vendor":i.vendor,"device":i.device,
                    "driver":i.driver,"driver_info":i.driver_info,"timestamp_queries":i.timestamp_queries}),
                json!({"solver_setup_s":solver_setup,"input_setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,
                "readback_s":t.readback_seconds,"device_s":t.device_seconds,
                "allocated_gpu_buffer_bytes":t.allocated_buffer_bytes,"chunks":t.chunks}),
            )
        }
    };
    let d = *trial.diagnostics();
    // Save a diagnostic candidate before the independent benchmark gates; a
    // failing trial is retained but cannot be described as a successful solve.
    write_f32(&out.join("trial.f32"), trial.state().populations())?;
    let diagnostic = json!({"steps":d.steps,"maximum_mach":d.maximum_mach,"initial_mass_lattice":d.initial_mass_lattice,
        "final_mass_lattice":d.final_mass_lattice,"relative_mass_drift":(d.final_mass_lattice/d.initial_mass_lattice-1.).abs(),
        "final_maximum_density_departure":d.maximum_density_departure});
    let state = match trial.commit(Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 0.002,
    }) {
        Ok(value) => value,
        Err(error) => {
            report(
                &out.join("rejected.json"),
                &json!({"status":"rejected","diagnostics":diagnostic,"error":error.to_string()}),
            )?;
            return Err(error.into());
        }
    };
    let fields = state.fields()?;
    let write = Instant::now();
    write_f64(
        &out.join("velocity.f64"),
        fields.velocity_m_s.iter().flat_map(|v| v.iter().copied()),
    )?;
    write_f64(&out.join("density.f64"), fields.density_kg_m3.into_iter())?;
    let write_seconds = write.elapsed().as_secs_f64();
    Ok(
        json!({"schema":"hemo-direct-flow-benchmark-run-v1","status":"numerical_trial_committed",
        "case":case,"dimensions":[n,n,n],"cells":config.cells()?,"steps":steps,"wall_y":config.wall_y,
        "spacing_m":config.spacing_m,"timestep_s":config.timestep_s,"physical_time_s":config.timestep_s*steps as f64,
        "density_kg_m3":config.density_kg_m3,"dynamic_viscosity_pa_s":config.dynamic_viscosity_pa_s,
        "acceleration_x_m_s2":config.acceleration_x_m_s2,"relaxation_time":config.relaxation_time()?,
        "pressure_reference":if case=="channel" {"imposed affine gradient; no pressure boundary solve"} else {"periodic isothermal lattice equation of state; no pressure boundary solve"}, "backend":identity,
        "diagnostics":diagnostic,"initial_setup_s":initial_setup,"timing":timings,"output_write_s":write_seconds,
        "total_wall_s":total.elapsed().as_secs_f64(),"benchmark_gates_evaluated":false,
        "clinical_acceptance":false,"general_3d_flow_acceptance":false}),
    )
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 5 {
        return Err("usage: direct_flow_benchmark CASE N STEPS cpu|vulkan NEW_OUTPUT_DIR".into());
    }
    let n: usize = args[1].parse()?;
    let steps: usize = args[2].parse()?;
    let out = Path::new(&args[4]);
    fs::create_dir(out)?;
    match execute(&args[0], n, steps, &args[3], out) {
        Ok(record) => {
            report(&out.join("report.json"), &record)?;
            println!("{}", serde_json::to_string(&record)?);
            Ok(())
        }
        Err(error) => {
            report(
                &out.join("failure.json"),
                &json!({"status":"failed","case":args[0],"n":n,"steps":steps,
                "backend":args[3],"error":error.to_string(),"benchmark_passed":false}),
            )?;
            Err(error)
        }
    }
}
