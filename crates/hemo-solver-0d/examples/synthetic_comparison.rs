//! Archived synthetic shunt fixture exercised through the reusable comparison API.
use hemo_core::{boundary::*, *};
use hemo_solver_0d::{IntegratorOptions, circuit::*, comparison::*};
use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};
use uom::si::{time::second, volume::cubic_meter};

fn scenario(id: &str, systemic: f64) -> Scenario {
    let volume = |ml| Volume::new::<cubic_meter>(ml * 1e-6);
    let resistance = |r| Resistance::from_si(r * PA_PER_MMHG * 1e6).unwrap();
    let vascular = |unstressed, compliance| Compartment {
        unstressed_volume: volume(unstressed),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(compliance * 1e-6 / PA_PER_MMHG).unwrap(),
            reference_pressure: pressure_from_mmhg(0.),
        },
    };
    let chamber = |min, max, atrium| Compartment {
        unstressed_volume: volume(10.),
        pressure_law: PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: min * PA_PER_MMHG * 1e6,
                maximum_pa_per_m3: max * PA_PER_MMHG * 1e6,
                period: Time::new::<second>(0.8),
                active_fraction: if atrium { 0.2 } else { 0.4 },
                phase: if atrium { 0.75 } else { 0. },
            },
        },
    };
    let compartments = vec![
        chamber(0.06, 2., false),
        vascular(700., 1.5),
        vascular(2500., 100.),
        chamber(0.05, 0.25, true),
        chamber(0.03, 0.8, false),
        vascular(100., 5.),
        vascular(400., 25.),
        chamber(0.05, 0.25, true),
    ];
    let links = [
        (0, 1, 0.01, true),
        (1, 2, systemic, false),
        (2, 3, 0.02, false),
        (3, 4, 0.005, true),
        (4, 5, 0.005, true),
        (5, 6, 0.1, false),
        (6, 7, 0.005, false),
        (7, 0, 0.005, true),
        (0, 4, 0.5, false),
    ]
    .into_iter()
    .map(|(from, to, r, valve)| Connection {
        from,
        to,
        forward_resistance: resistance(r),
        reverse_resistance: resistance(if valve { r * 1e4 } else { r }),
    })
    .collect();
    Scenario {
        id: id.into(),
        baseline: ClosedLoop::new(compartments, links).unwrap(),
        initial_volumes: [93., 835., 3000., 90., 176., 175., 550., 130.]
            .into_iter()
            .map(volume)
            .collect(),
    }
}
fn writer(path: &Path) -> std::io::Result<BufWriter<File>> {
    Ok(BufWriter::new(
        File::options().write(true).create_new(true).open(path)?,
    ))
}
fn write_run(
    dir: &Path,
    scenario: &str,
    candidate: &str,
    outcome: &RunOutcome,
    delta: Option<&Difference>,
    meta: &mut BufWriter<File>,
    summary: &mut BufWriter<File>,
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let (status, data) = match outcome {
        RunOutcome::PassedNumericalChecks(d) => ("passed", d),
        RunOutcome::RejectedNumerically(d) => ("rejected", d),
        RunOutcome::Failed(e) => {
            writeln!(meta, "{scenario},{candidate},failed,{e},,,,,")?;
            return Ok(());
        }
    };
    let c = &data.checks;
    let s = &data.summary;
    writeln!(
        meta,
        "{scenario},{candidate},{status},,{:0.17e},{:0.17e},{:0.17e},{:0.17e},{:0.17e}",
        c.relative_volume_drift,
        c.periodic_volume_difference,
        c.node_balance_tolerance_fraction,
        s.cycle_start_s,
        s.cycle_end_s
    )?;
    for (i, v) in s.mean_connection_flow_m3_s.iter().enumerate() {
        let change = delta
            .map(|d| format!("{:0.17e}", d.mean_connection_flow_m3_s[i]))
            .unwrap_or_default();
        writeln!(
            summary,
            "{scenario},{candidate},flow,{i},{v:0.17e},,{change},"
        )?;
    }
    for (i, v) in s.sampled_pressure_range_pa.iter().enumerate() {
        let change = delta
            .map(|d| {
                format!(
                    "{:0.17e},{:0.17e}",
                    d.sampled_pressure_range_pa[i][0], d.sampled_pressure_range_pa[i][1]
                )
            })
            .unwrap_or_else(|| ",".into());
        writeln!(
            summary,
            "{scenario},{candidate},pressure,{i},{:0.17e},{:0.17e},{change}",
            v[0], v[1]
        )?;
    }
    for (i, v) in s.final_volume_m3.iter().enumerate() {
        let change = delta
            .map(|d| format!("{:0.17e}", d.final_volume_m3[i]))
            .unwrap_or_default();
        writeln!(
            summary,
            "{scenario},{candidate},volume,{i},{v:0.17e},,{change},"
        )?;
    }
    let mut trace = writer(&dir.join(format!("{scenario}-{candidate}.csv")))?;
    write!(trace, "time_s")?;
    for i in 0..data.trajectory.volumes_m3[0].len() {
        write!(trace, ",volume_{i}_m3")?;
    }
    for i in 0..data.trajectory.cumulative_transfer_m3[0].len() {
        write!(trace, ",transfer_{i}_m3")?;
    }
    writeln!(trace)?;
    for ((t, v), q) in data
        .trajectory
        .times_seconds
        .iter()
        .zip(&data.trajectory.volumes_m3)
        .zip(&data.trajectory.cumulative_transfer_m3)
    {
        write!(trace, "{t:0.17e}")?;
        for x in v.iter().chain(q) {
            write!(trace, ",{x:0.17e}")?;
        }
        writeln!(trace)?;
    }
    trace.flush()?;
    Ok(())
}
fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 2 {
        return Err("usage: synthetic_comparison OUTPUT_DIR".into());
    }
    let out = Path::new(&args[1]);
    let request = ComparisonRequest {
        scenarios: vec![
            scenario("low", 0.8),
            scenario("nominal", 1.),
            scenario("high", 1.2),
        ],
        candidates: vec![
            Candidate {
                id: "partial".into(),
                connection_index: 8,
                restriction: FlowRestriction::ResistanceMultiplier(4.),
            },
            Candidate {
                id: "closed".into(),
                connection_index: 8,
                restriction: FlowRestriction::Closed,
            },
        ],
        plan: ComparisonPlan {
            period_s: 0.8,
            cycles: 500,
            samples_per_cycle: 200,
            integrator: IntegratorOptions {
                relative_tolerance: 1e-8,
                absolute_tolerance: 1e-14,
                maximum_step_seconds: 0.004,
                ..Default::default()
            },
            limits: NumericalLimits {
                maximum_relative_volume_drift: 1e-9,
                maximum_periodic_volume_difference: 0.005,
                periodic_volume_floor_m3: 1e-6,
                node_balance_absolute_m3: 1e-13,
                node_balance_relative: 1e-10,
            },
        },
    };
    let report = compare(&request)?;
    fs::create_dir(out)?;
    let mut meta = writer(&out.join("runs.csv"))?;
    writeln!(
        meta,
        "scenario,candidate,status,error,volume_drift,periodic_difference,balance_fraction,cycle_start_s,cycle_end_s"
    )?;
    let mut summary = writer(&out.join("summary.csv"))?;
    writeln!(
        summary,
        "scenario,candidate,kind,index,low,high,delta_low,delta_high"
    )?;
    for scenario in &report.scenarios {
        write_run(
            out,
            &scenario.scenario_id,
            "baseline",
            &scenario.baseline,
            None,
            &mut meta,
            &mut summary,
        )?;
        for candidate in &scenario.candidates {
            write_run(
                out,
                &scenario.scenario_id,
                &candidate.candidate_id,
                &candidate.outcome,
                candidate.difference.as_ref(),
                &mut meta,
                &mut summary,
            )?;
        }
    }
    meta.flush()?;
    summary.flush()?;
    Ok(())
}
