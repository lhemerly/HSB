//! Synthetic chamber and inertial-vessel comparison fixture.
use hemo_core::{
    Time, Volume,
    boundary::Resistance,
    uom::si::{time::second, volume::cubic_meter},
};
use hemo_solver_0d::{
    IntegratorOptions,
    circuit::{AsymmetricElastance, Compartment, Connection, PressureLaw},
    inertial_circuit::{InertialCircuit, InertialEdge},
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
                period: Time::new::<second>(1.),
                start_seconds: start,
                contraction_seconds: 0.12,
                relaxation_seconds: 0.28,
            },
        },
    };
    let model = InertialCircuit::new(
        vec![chamber(1., 4., 0.), chamber(2., 2., 0.5)],
        vec![Connection {
            from: 1,
            to: 0,
            forward_resistance: Resistance::from_si(1.)?,
            reverse_resistance: Resistance::from_si(10.)?,
        }],
        vec![InertialEdge {
            from: 0,
            to: 1,
            resistance: Some(Resistance::from_si(0.5)?),
            inertance_pa_s2_per_m3: 0.2,
        }],
        1.,
    )?;
    let times: Vec<_> = (0..=3 * intervals)
        .map(|i| i as f64 / intervals as f64)
        .collect();
    let trajectory = model.simulate(
        &[
            Volume::new::<cubic_meter>(1.2),
            Volume::new::<cubic_meter>(1.),
        ],
        &[0.],
        &times,
        IntegratorOptions {
            relative_tolerance: 1e-11,
            absolute_tolerance: 1e-12,
            initial_step_seconds: 1e-5,
            maximum_step_seconds: 0.0005,
            ..Default::default()
        },
    )?;
    println!("time,volume_a,volume_b,pressure_a,pressure_b,flow_ab,flow_ba");
    for (i, &t) in times.iter().enumerate() {
        let v = &trajectory.volumes_m3[i];
        let a = model.compartments()[0].pressure_pa(t, v[0]);
        let b = model.compartments()[1].pressure_pa(t, v[1]);
        let ab = trajectory.inertial_flows_m3_s[i][0];
        let ba = model.resistive_edges()[0].flow_m3_s(b, a);
        println!(
            "{t:.17e},{:.17e},{:.17e},{a:.17e},{b:.17e},{ab:.17e},{ba:.17e}",
            v[0], v[1]
        );
    }
    Ok(())
}
