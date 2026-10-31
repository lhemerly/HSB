//! Synthetic branched junction and inertial-return external-solver fixture.
use hemo_core::{
    Time, Volume,
    boundary::Resistance,
    uom::si::{time::second, volume::cubic_meter},
};
use hemo_solver_0d::{
    IntegratorOptions,
    circuit::{AsymmetricElastance, Compartment, PressureLaw},
    inertial_circuit::{InertialCircuit, InertialEdge, JunctionArm, ResistiveJunction},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let intervals: usize = std::env::args()
        .nth(1)
        .ok_or("missing intervals")?
        .parse()?;
    if intervals == 0 || intervals > 10_000 {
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
    let arm = |compartment, toward, from| -> Result<JunctionArm, hemo_core::Error> {
        Ok(JunctionArm {
            compartment,
            toward_junction: Resistance::from_si(toward)?,
            from_junction: Resistance::from_si(from)?,
        })
    };
    let model = InertialCircuit::new_with_junctions(
        vec![
            chamber(1., 4., 0.),
            chamber(2., 2., 0.5),
            chamber(2., 2., 0.5),
        ],
        vec![],
        vec![
            InertialEdge {
                from: 1,
                to: 0,
                resistance: None,
                inertance_pa_s2_per_m3: 0.2,
            },
            InertialEdge {
                from: 2,
                to: 0,
                resistance: None,
                inertance_pa_s2_per_m3: 0.3,
            },
        ],
        vec![ResistiveJunction {
            arms: vec![arm(0, 0.5, 5.)?, arm(1, 1., 1.)?, arm(2, 2., 2.)?],
        }],
        1.,
    )?;
    let times: Vec<_> = (0..=3 * intervals)
        .map(|i| i as f64 / intervals as f64)
        .collect();
    let result = model.simulate(
        &[
            Volume::new::<cubic_meter>(1.2),
            Volume::new::<cubic_meter>(1.),
            Volume::new::<cubic_meter>(1.1),
        ],
        &[0., 0.],
        &times,
        IntegratorOptions {
            relative_tolerance: 1e-11,
            absolute_tolerance: 1e-12,
            initial_step_seconds: 1e-5,
            maximum_step_seconds: 0.0005,
            ..Default::default()
        },
    )?;
    println!(
        "time,volume_a,volume_b,volume_c,pressure_a,pressure_b,pressure_c,flow_aj,flow_bj,flow_cj,flow_ba,flow_ca"
    );
    for (i, &t) in times.iter().enumerate() {
        let v = &result.volumes_m3[i];
        let p: Vec<_> = model
            .compartments()
            .iter()
            .zip(v)
            .map(|(c, v)| c.pressure_pa(t, *v))
            .collect();
        let junction = model.junction_states(t, v)?;
        let f = &junction[0].flows_m3_s;
        let q = &result.inertial_flows_m3_s[i];
        println!(
            "{t:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            v[0], v[1], v[2], p[0], p[1], p[2], f[0], f[1], f[2], q[0], q[1]
        );
    }
    Ok(())
}
