//! Published-model-inspired svOneDSolver bifurcation RCR research comparison.
use hemo_core::{
    Area, DynamicViscosity, Length, MassDensity, Pressure, Time, VolumeRate,
    boundary::{Compliance, FlowRestriction, Resistance, WindkesselRcr},
    uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
        volume_rate::cubic_meter_per_second,
    },
};
use hemo_solver_1d::{
    Boundary, CellState, Tube, WallLaw,
    coupling::JunctionModel,
    network::{Network, NetworkNode, NetworkOptions, NetworkSegment, SpatialScheme},
};
use std::{env, fs};

fn waveform(path: &str) -> Result<Vec<(f64, f64)>, Box<dyn std::error::Error>> {
    let text = fs::read_to_string(path)?;
    let body = text
        .split_once("DATATABLE PULS_FLOW LIST")
        .ok_or("missing waveform")?
        .1
        .split_once("ENDDATATABLE")
        .ok_or("unterminated waveform")?
        .0;
    let mut values = Vec::new();
    for row in body.lines().filter(|s| !s.trim().is_empty()) {
        let p: Vec<_> = row.split_whitespace().collect();
        if p.len() != 2 {
            return Err("invalid waveform row".into());
        }
        let t: f64 = p[0].parse()?;
        let q: f64 = p[1].parse()?;
        if !t.is_finite() || !q.is_finite() || values.last().is_some_and(|(last, _)| *last >= t) {
            return Err("invalid waveform data".into());
        }
        values.push((t, q * 1e-6));
    }
    if values.len() != 256 || values[0].0 != 0. || (values[255].0 - 1.087_f64).abs() > 1e-12 {
        return Err("unexpected waveform extent".into());
    }
    Ok(values)
}
fn evaluate(values: &[(f64, f64)], t: f64) -> f64 {
    let phase = t.rem_euclid(values[values.len() - 1].0);
    let i = values
        .partition_point(|v| v.0 <= phase)
        .clamp(1, values.len() - 1);
    let (a, b) = (values[i - 1], values[i]);
    a.1 + (b.1 - a.1) * (phase - a.0) / (b.0 - a.0)
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().collect();
    if !(4..=5).contains(&args.len()) {
        return Err(
            "usage: svoned_bifurcation_rcr UPSTREAM_INPUT 20|40|80|160 0.125|0.25 [square|olufsen]"
                .into(),
        );
    }
    let law = match args.get(4).map(String::as_str) {
        None | Some("square") => WallLaw::SquareRoot,
        Some("olufsen") => WallLaw::Olufsen,
        _ => return Err("unknown wall law".into()),
    };
    let cells: usize = args[2].parse()?;
    if ![20, 40, 80, 160].contains(&cells) {
        return Err("unsupported grid".into());
    }
    let cfl: f64 = args[3].parse()?;
    if cfl != 0.125 && cfl != 0.25 {
        return Err("unsupported CFL".into());
    }
    let values = waveform(&args[1])?;
    let areas = [
        2.32352192659501e-4,
        1.13097335529233e-4,
        1.13097335529233e-4,
    ];
    let lengths = [0.086, 0.085, 0.085];
    let radii_cm = [0.86, 0.6, 0.6];
    let mut tubes = Vec::new();
    let mut segments = Vec::new();
    for i in 0..3 {
        let k = (4. / 3.) * (2e7_f64 * (-22.5267_f64 * radii_cm[i]).exp() + 8.65e5) * 0.1;
        let tube = Tube::new(
            Length::new::<meter>(lengths[i]),
            Area::new::<square_meter>(areas[i]),
            Pressure::new::<pascal>(10000.),
            Pressure::new::<pascal>(k),
            MassDensity::new::<kilogram_per_cubic_meter>(1060.),
            DynamicViscosity::new::<pascal_second>(0.004),
        )?
        .with_wall_law(law);
        let state = CellState {
            area: Area::new::<square_meter>(areas[i]),
            flow: VolumeRate::new::<cubic_meter_per_second>(0.),
        };
        let (start, end) = if i == 0 { (0, 1) } else { (1, i + 1) };
        segments.push(NetworkSegment::new(
            i as u32,
            start,
            end,
            tube,
            vec![state; cells],
        )?);
        tubes.push(tube);
    }
    let rcr = WindkesselRcr {
        proximal: Resistance::from_si(6.8123e7)?,
        distal: Resistance::from_si(3.1013e9)?,
        compliance: Compliance::from_si(3.6664e-10)?,
        venous_pressure: Pressure::new::<pascal>(0.),
    };
    let terminal = || NetworkNode::Rcr {
        parameters: rcr,
        initial_capacitor_pressure: Pressure::new::<pascal>(10000.),
    };
    let mut net = Network::new(
        segments,
        vec![
            NetworkNode::External,
            NetworkNode::Junction(JunctionModel::StaticPressure),
            terminal(),
            terminal(),
        ],
        NetworkOptions {
            cfl,
            ..Default::default()
        },
    )?
    .with_spatial_scheme(SpatialScheme::WenoZ5)?
    .with_extrapolated_prescribed_flow(true)?;
    for i in 0..3 {
        net.set_restriction(i, FlowRestriction::ResistanceMultiplier(2.75))?;
    }
    let inlet = |_: usize, t: f64| {
        Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
            evaluate(&values, t),
        )))
    };
    let mut samples = Vec::new();
    let mut balance = 0.;
    let mut steps = 0usize;
    for i in 0..=200 {
        if i > 0 {
            let report = net.advance(Time::new::<second>(0.01087), inlet)?;
            balance += report.volume_balance_error.value.abs();
            steps += report.steps;
        }
        let faces = net.boundary_states(inlet)?;
        let mut vessels = Vec::new();
        for (j, segment) in net.segments().iter().enumerate() {
            let state=segment.vessel().cells().map(|s|Ok(serde_json::json!({"area_m2":s.area.value,"flow_m3_s":s.flow.value,"pressure_pa":tubes[j].pressure(s.area)?.value}))).collect::<Result<Vec<_>,hemo_core::Error>>()?;
            let face = faces[j];
            let pack = |s: CellState| -> Result<serde_json::Value, hemo_core::Error> {
                Ok(
                    serde_json::json!({"area_m2":s.area.value,"flow_m3_s":s.flow.value,"pressure_pa":tubes[j].pressure(s.area)?.value}),
                )
            };
            vessels.push(
                serde_json::json!({"cells":state,"start":pack(face.start)?,"end":pack(face.end)?}),
            );
        }
        samples.push(serde_json::json!({"time_s":net.time_seconds(),"segments":vessels,"capacitor_pressure_pa":[net.capacitor_pressure(2).ok_or("missing capacitor")?.value,net.capacitor_pressure(3).ok_or("missing capacitor")?.value]}));
    }
    let mut output = serde_json::json!({"cells":cells,"cfl":cfl,"method":"wenoz","flow_boundary":"extrapolated","drag_multiplier":2.75,"accepted_steps":steps,"sum_absolute_volume_balance_m3":balance,"samples":samples});
    if law == WallLaw::Olufsen {
        output["wall_law"] = "olufsen".into();
    }
    println!("{output}");
    Ok(())
}
