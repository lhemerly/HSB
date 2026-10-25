//! Synthetic stent -> refreshed centerlines -> piecewise 1D/RCR simulation.
//! Run with --gpu to exercise the hardware backend. No case is published.
#[path = "../tests/common/mod.rs"]
mod common;
use hemo_core::uom::si::{
    area::square_meter, dynamic_viscosity::pascal_second, length::meter,
    mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
    volume_rate::cubic_meter_per_second,
};
use hemo_core::{
    Area, DynamicViscosity, Length, MassDensity, Pressure, Time, VolumeRate,
    boundary::{Compliance, Resistance, WindkesselRcr},
    wall::ElasticWall,
};
use hemo_geom::{
    Vector3,
    extraction::{CenterlineOptions, CenterlineRequest, VoronoiCenterlines},
};
use hemo_intervene::{CpuDeformer, MeshDeformer, revision::*};
use hemo_solver_1d::{
    Boundary, CellState, Tube,
    coupling::JunctionModel,
    network::{Network, NetworkNode, NetworkSegment},
};
use std::time::Instant;

fn parameters(section: SectionProperties) -> hemo_core::Result<serde_json::Value> {
    let area = Area::new::<square_meter>(std::f64::consts::PI * section.radius.value.powi(2));
    let tube = hemo_solver_1d::Tube::from_wall(
        Length::new::<meter>(0.01),
        area,
        Pressure::new::<pascal>(10_000.0),
        section.wall,
        MassDensity::new::<kilogram_per_cubic_meter>(1060.0),
        DynamicViscosity::new::<pascal_second>(0.004),
    )?;
    Ok(
        serde_json::json!({"radius_m":section.radius.value,"assumed_circular_area_m2":area.value,"effective_wall":section.wall,"tube_stiffness_pa":section.wall.tube_stiffness(section.radius)?.value,"reference_wave_speed_m_s":tube.wave_speed_m_s(area)?}),
    )
}
fn simulate_revision(revision: &AnatomyRevision) -> hemo_core::Result<serde_json::Value> {
    // Assembly stays at the application layer: the solver has no geometry or
    // intervention dependency. This example covers its single known branch.
    let mut cuts = (0..=12).map(|i| i as f64 / 12.0).collect::<Vec<_>>();
    for patch in revision.wall_patches() {
        cuts.extend([patch.interval().start_s(), patch.interval().end_s()]);
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let count = cuts.len() - 1;
    let length = revision.centerlines().branch_length_m(0)?;
    let mut segments = Vec::new();
    let mut restrictions = Vec::new();
    for (i, interval) in cuts.windows(2).enumerate() {
        let section = revision.section(0, 0.5 * (interval[0] + interval[1]))?;
        let area = Area::new::<square_meter>(std::f64::consts::PI * section.radius.value.powi(2));
        let tube = Tube::from_wall(
            Length::new::<meter>(length * (interval[1] - interval[0])),
            area,
            Pressure::new::<pascal>(10_000.0),
            section.wall,
            MassDensity::new::<kilogram_per_cubic_meter>(1060.0),
            DynamicViscosity::new::<pascal_second>(0.004),
        )?;
        segments.push(NetworkSegment::new(
            i as u32,
            i,
            i + 1,
            tube,
            vec![
                CellState {
                    area,
                    flow: VolumeRate::new::<cubic_meter_per_second>(0.0),
                };
                16
            ],
        )?);
        // A branch closure blocks its distal port once, not every subdivision.
        if !matches!(section.restriction, FlowRestriction::Closed) || i == count - 1 {
            restrictions.push((i as u32, section.restriction));
        }
    }
    let mut nodes = vec![NetworkNode::Junction(JunctionModel::TotalPressure); count + 1];
    nodes[0] = NetworkNode::External;
    nodes[count] = NetworkNode::Rcr {
        parameters: WindkesselRcr {
            proximal: Resistance::from_si(1e9)?,
            distal: Resistance::from_si(4e9)?,
            compliance: Compliance::from_si(2e-10)?,
            venous_pressure: Pressure::new::<pascal>(10_000.0),
        },
        initial_capacitor_pressure: Pressure::new::<pascal>(10_000.0),
    };
    let mut network = Network::new(segments, nodes, Default::default())?;
    for (id, restriction) in restrictions {
        network.set_restriction(id, restriction)?;
    }
    let boundary = |_, t: f64| {
        Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
            2e-7 * (std::f64::consts::PI * t / 0.2).sin().powi(2),
        )))
    };
    let mut peak_inlet = 10_000.0_f64;
    let mut peak_drop = 0.0_f64;
    let mut balance = 0.0;
    let mut external_volume = 0.0;
    let mut distal_volume = 0.0;
    let mut steps = 0;
    let started = Instant::now();
    for i in 1..=50 {
        let target = i as f64 * 0.004;
        let report = network.advance(
            Time::new::<second>(target - network.time_seconds()),
            boundary,
        )?;
        let states = network.boundary_states(boundary)?;
        let inlet = network.segments()[0]
            .vessel()
            .tube()
            .pressure(states[0].start.area)?
            .value;
        let outlet = network.segments()[count - 1]
            .vessel()
            .tube()
            .pressure(states[count - 1].end.area)?
            .value;
        peak_inlet = peak_inlet.max(inlet);
        peak_drop = peak_drop.max(inlet - outlet);
        balance += report.volume_balance_error.value;
        external_volume += report.external_volume_in.value;
        distal_volume += report.distal_volume_out.value;
        steps += report.steps;
    }
    Ok(serde_json::json!({
        "anatomy_revision_id":revision.id(), "segments":count, "cells_per_segment":16,
        "duration_seconds":network.time_seconds(), "output_interval_seconds":0.004,
        "steps":steps, "simulation_wall_seconds":started.elapsed().as_secs_f64(),
        "sampled_peak_inlet_pressure_pa":peak_inlet, "sampled_peak_vessel_pressure_drop_pa":peak_drop,
        "final_capacitor_pressure_pa":network.capacitor_pressure(count).unwrap().value,
        "external_volume_in_m3":external_volume, "distal_volume_out_m3":distal_volume,
        "summed_volume_balance_error_m3":balance,
    }))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if !args.is_empty() && args != ["--gpu"] {
        return Err("usage: revision_demo [--gpu]".into());
    }
    let (deformer, hardware): (Box<dyn MeshDeformer>, serde_json::Value) = if args.is_empty() {
        (Box::new(CpuDeformer), serde_json::Value::Null)
    } else {
        #[cfg(feature = "gpu")]
        {
            let gpu = hemo_intervene::gpu::GpuDeformer::new()?;
            let info = serde_json::to_value(gpu.identity())?;
            (Box::new(gpu), info)
        }
        #[cfg(not(feature = "gpu"))]
        {
            return Err("GPU feature is disabled".into());
        }
    };
    let wall = |e| {
        ElasticWall::new(
            Pressure::new::<pascal>(e),
            Length::new::<meter>(0.0002),
            0.5,
        )
    };
    let (surface, _, _) = common::fixture(25, 16, 1, Vector3::zeros());
    let request = CenterlineRequest::from_inlet_boundary(&surface, 0)?;
    let options = RevisionOptions {
        centerlines: CenterlineOptions {
            sample_spacing_m: 0.002,
            ..Default::default()
        },
        ..Default::default()
    };
    let baseline =
        AnatomyRevision::extract(surface, request, wall(300_000.0)?, options.centerlines)?;
    let engine = InterventionEngine::new(deformer.as_ref(), &VoronoiCenterlines, options)?;
    let started = Instant::now();
    let revised = engine.apply_batch(
        &baseline,
        &[Intervention::Stent {
            interval: BranchInterval::new(0, 0.3, 0.7)?,
            target_radius: Length::new::<meter>(0.0018),
            blend: Length::new::<meter>(0.0),
            effective_wall: wall(1_200_000.0)?,
        }],
    )?;
    let elapsed = started.elapsed().as_secs_f64();
    let restricted = engine.apply_batch(
        &revised,
        &[Intervention::Occlude {
            branch_id: 0,
            restriction: FlowRestriction::ResistanceMultiplier(4.0),
        }],
    )?;
    println!(
        "{}",
        serde_json::to_string_pretty(&serde_json::json!({
            "schema":"hemo-intervention-revision-demo-v2", "data_kind":"synthetic", "published_case":false,
            "clinical_prediction":false, "backend":if args.is_empty(){"cpu"}else{"gpu"},"hardware":hardware,
            "root_id":baseline.id(),"revision_id":revised.id(),"parent_id":revised.parent_id(),"generation":revised.generation(),
            "vertices":baseline.surface().mesh().vertices().len(),"total_intervention_seconds":elapsed,
            "baseline_section":parameters(baseline.section(0,0.5)?)?,"revised_section":parameters(revised.section(0,0.5)?)?,
            "baseline_network":simulate_revision(&baseline)?,"revised_network":simulate_revision(&revised)?,
            "restricted_revised_network":simulate_revision(&restricted)?,
            "actions":revised.history(),"limitations":["Synthetic sections use midpoint circular-area approximations and a prescribed test pulse; no patient calibration.","Full centerline extraction is included; this is not a sub-10 ms acceptance benchmark.","Network timing is separate from intervention timing.","No 3D surrogate, cardiac valve loop, hyperemia or FFR simulation is run."]
        }))?
    );
    Ok(())
}
