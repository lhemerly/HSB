//! Synthetic reversing-flow fixture; not a patient or clinical simulation.
use hemo_core::{boundary::*, *};
use hemo_solver_0d::{IntegratorOptions, circuit::*};
use std::io::{self, BufWriter, Write};
use uom::si::{pressure::pascal, time::second, volume::cubic_meter};

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let v = |x| Volume::new::<cubic_meter>(x);
    let chamber = Compartment {
        unstressed_volume: v(1e-4),
        pressure_law: PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: 1e8,
                maximum_pa_per_m3: 1e9,
                period: Time::new::<second>(1.),
                active_fraction: 0.5,
                phase: 0.,
            },
        },
    };
    let vessel = Compartment {
        unstressed_volume: v(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(1e-8)?,
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    let link = Connection {
        from: 0,
        to: 1,
        forward_resistance: Resistance::from_si(2e9)?,
        reverse_resistance: Resistance::from_si(3e9)?,
    };
    let circuit = ClosedLoop::new(vec![chamber, vessel], vec![link])?;
    let times: Vec<_> = (0..=16).map(|i| i as f64 * 0.125).collect();
    let result = circuit.simulate_with_directional_transfers(
        &[v(1.5e-4), v(1.5e-4)],
        &times,
        IntegratorOptions {
            relative_tolerance: 1e-10,
            absolute_tolerance: 1e-15,
            ..Default::default()
        },
    )?;
    let mut output = BufWriter::new(io::stdout().lock());
    writeln!(
        output,
        "time_s,volume_0_m3,volume_1_m3,forward_m3,reverse_m3"
    )?;
    for (i, time) in times.iter().enumerate() {
        writeln!(
            output,
            "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            time,
            result.volumes_m3[i][0],
            result.volumes_m3[i][1],
            result.cumulative_forward_m3[i][0],
            result.cumulative_reverse_m3[i][0]
        )?;
    }
    output.flush()?;
    eprintln!(
        "accepted_steps={} rejected_steps={}",
        result.accepted_steps, result.rejected_steps
    );
    Ok(())
}
