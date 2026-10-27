//! Fixed synthetic experiment. All values are research fixtures, not patient parameters.
use hemo_core::{boundary::*, *};
use hemo_solver_0d::{IntegratorOptions, circuit::*};
use std::{
    fs::File,
    io::{BufWriter, Write},
};
use uom::si::{time::second, volume::cubic_meter};

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if !(args.len() == 5
        || (args.len() == 6
            && [
                "transfers",
                "energy",
                "windowed-energy",
                "window-0.05",
                "window-0.025",
            ]
            .contains(&args[5].as_str())))
    {
        return Err(
            "usage: synthetic_shunt SCENARIO CANDIDATE PRECISION OUTPUT [transfers|energy|windowed-energy|window-0.05|window-0.025]".into(),
        );
    }
    let systemic = match args[1].as_str() {
        "low" => 0.8,
        "nominal" => 1.,
        "high" => 1.2,
        _ => return Err("scenario".into()),
    };
    let volume = |ml| Volume::new::<cubic_meter>(ml * 1e-6);
    let resistance = |r| Resistance::from_si(r * PA_PER_MMHG * 1e6).unwrap();
    let vascular = |unstressed_ml, compliance_ml_mmhg| Compartment {
        unstressed_volume: volume(unstressed_ml),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(compliance_ml_mmhg * 1e-6 / PA_PER_MMHG).unwrap(),
            reference_pressure: pressure_from_mmhg(0.),
        },
    };
    let chamber = |minimum, maximum, atrium| Compartment {
        unstressed_volume: volume(10.),
        pressure_law: PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: minimum * PA_PER_MMHG * 1e6,
                maximum_pa_per_m3: maximum * PA_PER_MMHG * 1e6,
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
    let baseline = ClosedLoop::new(compartments, links)?;
    let circuit = match args[2].as_str() {
        "baseline" => baseline.clone(),
        "partial" => {
            baseline.with_restricted_connection(8, FlowRestriction::ResistanceMultiplier(4.))?
        }
        "closed" => baseline.with_restricted_connection(8, FlowRestriction::Closed)?,
        _ => return Err("candidate".into()),
    };
    let (rtol, atol, max_step) = match args[3].as_str() {
        "standard" => (1e-8, 1e-14, 0.004),
        "refined" => (1e-9, 1e-15, 0.002),
        _ => return Err("precision".into()),
    };
    let initial: Vec<_> = [93., 835., 3000., 90., 176., 175., 550., 130.]
        .into_iter()
        .map(volume)
        .collect();
    let mut times = vec![0.];
    times.extend((0..=400).map(|i| 398.4 + i as f64 * 0.004));
    let options = IntegratorOptions {
        relative_tolerance: rtol,
        absolute_tolerance: atol,
        maximum_step_seconds: max_step,
        ..Default::default()
    };
    let (volumes, transfers, energy, accepted, rejected) =
        if args.len() == 6 && args[5] != "transfers" {
            let trajectory = if args[5] == "energy" {
                circuit.simulate_with_energy(&initial, &times, options, 100. * PA_PER_MMHG)?
            } else {
                let window = match args[5].as_str() {
                    "window-0.05" => 0.05,
                    "window-0.025" => 0.025,
                    _ => 0.2,
                };
                circuit.simulate_with_windowed_energy(
                    &initial,
                    &times,
                    options,
                    100. * PA_PER_MMHG,
                    window,
                )?
            };
            (
                trajectory.volumes_m3,
                Some(trajectory.cumulative_transfer_m3),
                Some((
                    trajectory.cumulative_dissipation_j,
                    trajectory.cumulative_activation_j,
                    trajectory.stored_energy_j,
                )),
                trajectory.accepted_steps,
                trajectory.rejected_steps,
            )
        } else if args.len() == 6 {
            let trajectory = circuit.simulate_with_transfers(&initial, &times, options)?;
            (
                trajectory.volumes_m3,
                Some(trajectory.cumulative_transfer_m3),
                None,
                trajectory.accepted_steps,
                trajectory.rejected_steps,
            )
        } else {
            let trajectory = circuit.simulate(&initial, &times, options)?;
            (
                trajectory.states,
                None,
                None,
                trajectory.accepted_steps,
                trajectory.rejected_steps,
            )
        };
    let mut output = BufWriter::new(
        File::options()
            .write(true)
            .create_new(true)
            .open(&args[4])?,
    );
    write!(
        output,
        "time_s,lv_m3,sa_m3,sv_m3,ra_m3,rv_m3,pa_m3,pv_m3,la_m3"
    )?;
    if transfers.is_some() {
        for i in 0..circuit.connections().len() {
            write!(output, ",transfer_{i}_m3")?;
        }
    }
    if energy.is_some() {
        for i in 0..circuit.connections().len() {
            write!(output, ",dissipation_{i}_j")?;
        }
        for i in 0..circuit.compartments().len() {
            write!(output, ",activation_{i}_j")?;
        }
        for i in 0..circuit.compartments().len() {
            write!(output, ",stored_{i}_j")?;
        }
    }
    writeln!(output)?;
    for (i, (time, state)) in times.iter().zip(&volumes).enumerate() {
        write!(output, "{time:.17e}")?;
        for v in state {
            write!(output, ",{v:.17e}")?;
        }
        if let Some(transfer) = &transfers {
            for v in &transfer[i] {
                write!(output, ",{v:.17e}")?;
            }
        }
        if let Some((dissipation, activation, stored)) = &energy {
            for value in dissipation[i]
                .iter()
                .chain(&activation[i])
                .chain(&stored[i])
            {
                write!(output, ",{value:.17e}")?;
            }
        }
        writeln!(output)?;
    }
    output.flush()?;
    eprintln!(
        "accepted_steps={} rejected_steps={} links={}",
        accepted,
        rejected,
        circuit.connections().len()
    );
    Ok(())
}
