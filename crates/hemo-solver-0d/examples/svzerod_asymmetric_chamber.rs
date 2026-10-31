//! Synthetic asymmetric-activation, two-chamber cross-solver fixture.
use hemo_core::{
    Time, Volume,
    boundary::Resistance,
    uom::si::{time::second, volume::cubic_meter},
};
use hemo_solver_0d::{
    IntegratorOptions,
    circuit::{AsymmetricElastance, ClosedLoop, Compartment, Connection, PressureLaw},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let intervals: usize = std::env::args()
        .nth(1)
        .ok_or("missing intervals")?
        .parse()?;
    if intervals == 0 || intervals > 20_000 {
        return Err("intervals outside range".into());
    }
    let chamber = |minimum, maximum, start| Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(0.5),
        pressure_law: PressureLaw::AsymmetricChamber {
            elastance: AsymmetricElastance {
                minimum_pa_per_m3: minimum,
                maximum_pa_per_m3: maximum,
                period: Time::new::<second>(1.0),
                start_seconds: start,
                contraction_seconds: 0.12,
                relaxation_seconds: 0.28,
            },
        },
    };
    let edge = |from, to, forward, reverse| -> Result<Connection, hemo_core::Error> {
        Ok(Connection {
            from,
            to,
            forward_resistance: Resistance::from_si(forward)?,
            reverse_resistance: Resistance::from_si(reverse)?,
        })
    };
    let model = ClosedLoop::new(
        vec![chamber(1.0, 4.0, 0.0), chamber(2.0, 2.0, 0.5)],
        vec![edge(0, 1, 0.5, 5.0)?, edge(1, 0, 1.0, 10.0)?],
    )?;
    let times = (0..=3 * intervals)
        .map(|i| i as f64 / intervals as f64)
        .collect::<Vec<_>>();
    let options = IntegratorOptions {
        relative_tolerance: 1e-11,
        absolute_tolerance: 1e-12,
        initial_step_seconds: 1e-5,
        maximum_step_seconds: 0.0005,
        ..Default::default()
    };
    let result = model.simulate(
        &[
            Volume::new::<cubic_meter>(1.2),
            Volume::new::<cubic_meter>(1.0),
        ],
        &times,
        options,
    )?;
    println!("time,volume_a,volume_b,pressure_a,pressure_b,flow_ab,flow_ba");
    for (t, state) in times.iter().zip(&result.states) {
        let p = model.pressures_pa(*t, state)?;
        let ab = model.connections()[0].flow_m3_s(p[0], p[1]);
        let ba = model.connections()[1].flow_m3_s(p[1], p[0]);
        println!(
            "{t:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{ab:.17e},{ba:.17e}",
            state[0], state[1], p[0], p[1]
        );
    }
    Ok(())
}
