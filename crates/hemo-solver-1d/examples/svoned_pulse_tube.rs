//! Synthetic initially resting tube/RCR pulse for the documented svOneD comparison.
use hemo_core::{
    Area, DynamicViscosity, Length, MassDensity, Pressure, Time, VolumeRate,
    boundary::{Compliance, Resistance, WindkesselRcr},
    uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
        volume_rate::cubic_meter_per_second,
    },
};
use hemo_solver_1d::{
    Boundary, CellState, Tube,
    network::{Network, NetworkNode, NetworkOptions, NetworkSegment, SpatialScheme},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let cells = match std::env::args().nth(1).as_deref() {
        None | Some("50") => 50,
        Some("100") => 100,
        Some("200") => 200,
        Some("400") => 400,
        Some("800") => 800,
        _ => return Err("cell count must be 50, 100, 200, 400 or 800".into()),
    };
    let scheme = match std::env::args().nth(2).as_deref() {
        None | Some("maccormack") => SpatialScheme::MacCormack,
        Some("minmod") => SpatialScheme::LimitedFiniteVolume,
        Some("mc") => SpatialScheme::MonotonizedCentral,
        Some("wenoz") => SpatialScheme::WenoZ5,
        _ => return Err("scheme must be maccormack, minmod, mc or wenoz".into()),
    };
    let cfl = match std::env::args().nth(3).as_deref() {
        None | Some("0.5") => 0.5,
        Some("0.25") => 0.25,
        Some("0.125") => 0.125,
        Some("0.0625") => 0.0625,
        _ => return Err("CFL limit must be 0.5, 0.25, 0.125 or 0.0625".into()),
    };
    let smooth = match std::env::args().nth(4).as_deref() {
        None | Some("triangle") => false,
        Some("smooth") => true,
        _ => return Err("waveform must be triangle or smooth".into()),
    };
    let extrapolate_flow = match std::env::args().nth(5).as_deref() {
        None | Some("legacy") => false,
        Some("extrapolated") => true,
        _ => return Err("flow boundary must be legacy or extrapolated".into()),
    };
    let tube = Tube::new(
        Length::new::<meter>(0.1),
        Area::new::<square_meter>(1e-4),
        Pressure::new::<pascal>(0.),
        Pressure::new::<pascal>(4e5 / 3.),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )?;
    let initial = CellState {
        area: Area::new::<square_meter>(1e-4),
        flow: VolumeRate::new::<cubic_meter_per_second>(0.),
    };
    let rcr = WindkesselRcr {
        proximal: Resistance::from_si(5e6)?,
        distal: Resistance::from_si(5e6)?,
        compliance: Compliance::from_si(1e-8)?,
        venous_pressure: Pressure::new::<pascal>(0.),
    };
    let mut network = Network::new(
        vec![NetworkSegment::new(0, 0, 1, tube, vec![initial; cells])?],
        vec![
            NetworkNode::External,
            NetworkNode::Rcr {
                parameters: rcr,
                initial_capacitor_pressure: Pressure::new::<pascal>(0.),
            },
        ],
        NetworkOptions {
            cfl,
            ..Default::default()
        },
    )?
    .with_spatial_scheme(scheme)?
    .with_extrapolated_prescribed_flow(extrapolate_flow)?;
    let inlet = |_: usize, t: f64| {
        let q = if smooth && (0. ..=0.1).contains(&t) {
            2.5e-7 * (1. - (2. * std::f64::consts::PI * t / 0.1).cos())
        } else if smooth {
            0.
        } else {
            5e-7 * (1. - ((t - 0.05) / 0.05).abs()).clamp(0., 1.)
        };
        Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(q)))
    };
    let mut samples = Vec::new();
    let mut residual_sum = 0.;
    let mut steps = 0usize;
    for i in 0..=20 {
        if i > 0 {
            let report = network.advance(Time::new::<second>(0.005), inlet)?;
            residual_sum += report.volume_balance_error.value.abs();
            steps += report.steps;
        }
        let states=network.segments()[0].vessel().cells().map(|s| {
            Ok(serde_json::json!({"area_m2":s.area.value,"flow_m3_s":s.flow.value,"pressure_pa":tube.pressure(s.area)?.value}))
        }).collect::<Result<Vec<_>,hemo_core::Error>>()?;
        let terminal = network.boundary_states(inlet)?;
        samples.push(serde_json::json!({"time_s":network.time_seconds(),"cells":states,
            "outlet_flow_m3_s":terminal[0].end.flow.value,
            "outlet_pressure_pa":tube.pressure(terminal[0].end.area)?.value,
            "capacitor_pressure_pa":network.capacitor_pressure(1).ok_or("missing RCR capacitor")?.value}));
    }
    let mut output = serde_json::json!({"samples":samples,"sum_absolute_volume_balance_m3":residual_sum,"accepted_steps":steps});
    match scheme {
        SpatialScheme::MacCormack => {}
        SpatialScheme::LimitedFiniteVolume => output["spatial_scheme"] = "minmod".into(),
        SpatialScheme::MonotonizedCentral => output["spatial_scheme"] = "mc".into(),
        SpatialScheme::WenoZ5 => output["spatial_scheme"] = "wenoz".into(),
    }
    if cfl != 0.5 {
        output["cfl_limit"] = cfl.into();
    }
    if smooth {
        output["waveform"] = "smooth".into();
    }
    if extrapolate_flow {
        output["flow_boundary"] = "extrapolated".into();
    }
    println!("{output}");
    Ok(())
}
