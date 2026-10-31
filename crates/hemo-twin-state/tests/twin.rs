#[path = "../../hemo-intervene/tests/common/mod.rs"]
mod common;
use hemo_core::uom::si::{length::meter, pressure::pascal, time::second};
use hemo_core::{
    boundary::{Compliance, Resistance, WindkesselRcr},
    wall::ElasticWall,
    waveform::Waveform,
    *,
};
use hemo_dataset::policy::POLICY_VERSION;
use hemo_geom::{
    Vector3,
    extraction::{
        CenterlineOptions, CenterlineRequest, TopologyRefreshOptions, VoronoiCenterlines,
    },
};
use hemo_intervene::{CpuDeformer, revision::*};
use hemo_solver_1d::coupling::VesselEnd;
use hemo_twin_state::comparison::{AssumptionScenario, MAX_ASSUMPTION_SCENARIOS};
use hemo_twin_state::{assembly::*, twin::SimulationResult, *};
use std::sync::Arc;

fn wall(e: f64) -> ElasticWall {
    ElasticWall::new(
        Pressure::new::<pascal>(e),
        Length::new::<meter>(0.0002),
        0.5,
    )
    .unwrap()
}
fn root() -> AnatomyRevision {
    let (surface, _, _) = common::fixture(25, 16, 1, Vector3::zeros());
    let request = CenterlineRequest::from_inlet_boundary(&surface, 0).unwrap();
    AnatomyRevision::extract(
        surface,
        request,
        wall(300_000.0),
        CenterlineOptions {
            sample_spacing_m: 0.002,
            ..Default::default()
        },
    )
    .unwrap()
}
fn configuration() -> NetworkConfiguration {
    NetworkConfiguration {
        boundaries: BoundaryConditions::new(vec![
            (
                BranchPort {
                    branch_id: 0,
                    end: VesselEnd::Start,
                },
                TerminalCondition::Flow(
                    Waveform::new(
                        vec![0.0, 0.005, 0.01, 0.03],
                        vec![0.0, 5e-8, 0.0, 0.0],
                        true,
                    )
                    .unwrap(),
                ),
            ),
            (
                BranchPort {
                    branch_id: 0,
                    end: VesselEnd::End,
                },
                TerminalCondition::Rcr {
                    parameters: WindkesselRcr {
                        proximal: Resistance::from_si(1e9).unwrap(),
                        distal: Resistance::from_si(4e9).unwrap(),
                        compliance: Compliance::from_si(2e-10).unwrap(),
                        venous_pressure: Pressure::new::<pascal>(10_000.0),
                    },
                    initial_capacitor_pressure: Pressure::new::<pascal>(10_000.0),
                },
            ),
        ])
        .unwrap(),
        assembly: AssemblyOptions::default(),
    }
}
fn twin(limits: TwinLimits) -> DigitalTwin {
    DigitalTwin::new(root(), configuration(), POLICY_VERSION, limits).unwrap()
}
fn request() -> SimulationRequest {
    SimulationRequest {
        duration: Time::new::<second>(0.01),
        sample_interval: Time::new::<second>(0.002),
    }
}
fn pressure_scenario(name: &str, venous_pa: f64) -> AssumptionScenario {
    let mut config = configuration();
    let conditions = config
        .boundaries
        .entries()
        .iter()
        .map(|(&port, condition)| {
            let mut condition = condition.clone();
            if let TerminalCondition::Rcr {
                parameters,
                initial_capacitor_pressure,
            } = &mut condition
            {
                parameters.venous_pressure = Pressure::new::<pascal>(venous_pa);
                *initial_capacitor_pressure = Pressure::new::<pascal>(venous_pa);
            }
            (port, condition)
        })
        .collect();
    config.boundaries = BoundaryConditions::new(conditions).unwrap();
    AssumptionScenario {
        name: name.to_owned(),
        configuration: config,
    }
}
fn run(twin: &mut DigitalTwin) -> Arc<SimulationResult> {
    let job = twin.prepare_simulation().unwrap();
    let completion = std::thread::spawn(move || job.execute(request()))
        .join()
        .unwrap();
    twin.commit_simulation(completion).unwrap()
}
fn engine() -> InterventionEngine<'static> {
    InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions {
            centerlines: CenterlineOptions {
                sample_spacing_m: 0.002,
                ..Default::default()
            },
            ..Default::default()
        },
    )
    .unwrap()
}

fn resection(z: f64, sign: f64) -> Intervention {
    Intervention::Resection {
        planes: vec![
            hemo_geom::surface_ops::ClipPlane::new(
                hemo_geom::Point3::new(0.0, 0.0, z),
                Vector3::z() * sign,
            )
            .unwrap(),
        ],
    }
}
#[test]
fn resection_seals_cut_ends_and_restores_original_rcr_or_circuit_conditions_on_selection() {
    for config in [configuration(), closed_configuration()] {
        let mut twin =
            DigitalTwin::new(root(), config, POLICY_VERSION, Default::default()).unwrap();
        let root = twin.active_revision().id();
        let original_end = twin.active_revision().terminal(0, true).unwrap().id;
        let original_condition = format!("{:?}", twin.configuration().boundaries.entries());
        let baseline = run(&mut twin);
        twin.add_region(BranchInterval::new(0, 0.2, 0.8).unwrap())
            .unwrap();
        let pending = twin.prepare_simulation().unwrap();
        let revised = twin
            .apply_interventions(&engine(), &[resection(0.02513, 1.0)])
            .unwrap();
        assert!(pending.is_cancelled());
        assert!(twin.latest_result().is_none());
        assert_eq!(twin.regions().count(), 0);
        assert_eq!(twin.network().network().time_seconds(), 0.0);
        assert_eq!(baseline.anatomy_revision, root);
        assert_ne!(
            twin.active_revision().terminal(0, true).unwrap().id,
            original_end
        );
        assert!(matches!(
            twin.configuration().boundaries.entries()[&BranchPort {
                branch_id: 0,
                end: VesselEnd::End
            }],
            TerminalCondition::Closed
        ));
        let result = run(&mut twin);
        assert_eq!(result.anatomy_revision, revised);
        assert!(result.summed_volume_balance_error_m3.abs() < 1e-16);
        if result.model_kind == ModelKind::Coupled0d1d {
            assert!(result.total_circulation_volume_change_m3.unwrap().abs() < 1e-16);
        } else {
            assert!(result.external_volume_in_m3 > 0.0);
            assert_eq!(result.distal_volume_out_m3, 0.0);
        }
        twin.select_revision(root).unwrap();
        assert_eq!(
            format!("{:?}", twin.configuration().boundaries.entries()),
            original_condition
        );
        twin.select_revision(revised).unwrap();
        assert!(twin.active_revision().terminal(0, true).unwrap().sealed);
        // A sibling cut has a sealed START while retaining the original END.
        twin.select_revision(root).unwrap();
        let sibling = twin
            .apply_interventions(&engine(), &[resection(0.01487, -1.0)])
            .unwrap();
        assert_eq!(
            twin.active_revision().terminal(0, true).unwrap().id,
            original_end
        );
        assert!(matches!(
            twin.configuration().boundaries.entries()[&BranchPort {
                branch_id: 0,
                end: VesselEnd::Start
            }],
            TerminalCondition::Closed
        ));
        run(&mut twin);
        twin.select_revision(revised).unwrap();
        twin.select_revision(sibling).unwrap();
        twin.select_revision(root).unwrap();
        assert_eq!(
            format!("{:?}", twin.configuration().boundaries.entries()),
            original_condition
        );
    }
}
#[test]
fn disconnected_resection_components_are_closed_and_conserve_volume_in_a_prescribed_network() {
    let mut twin = twin(Default::default());
    let action = bypass_for(&twin);
    let bypass = twin.apply_interventions(&engine(), &[action]).unwrap();
    let original = format!("{:?}", twin.configuration().boundaries.entries());
    twin.apply_interventions(
        &engine(),
        &[resection(0.02513, 1.0), resection(0.01487, -1.0)],
    )
    .unwrap();
    let d = twin
        .active_revision()
        .history()
        .last()
        .unwrap()
        .resection
        .as_ref()
        .unwrap();
    assert_eq!(d.components.len(), 2);
    assert_eq!(twin.configuration().boundaries.entries().len(), 4);
    assert!(
        twin.configuration()
            .boundaries
            .entries()
            .values()
            .all(|c| matches!(c, TerminalCondition::Closed))
    );
    let initial = twin.network().network().stored_volume();
    let result = run(&mut twin);
    assert_eq!(result.external_volume_in_m3, 0.0);
    assert_eq!(result.distal_volume_out_m3, 0.0);
    assert!((twin.network().network().stored_volume().value - initial.value).abs() < 1e-18);
    assert_eq!(result.frames.last().unwrap().branches.len(), 2);
    twin.select_revision(bypass).unwrap();
    assert_eq!(
        format!("{:?}", twin.configuration().boundaries.entries()),
        original
    );
}
#[test]
fn resection_assembly_and_owner_validation_failures_preserve_live_state() {
    let mut config = configuration();
    config.assembly.minimum_segment_length = Length::new::<meter>(0.0001);
    let mut twin = DigitalTwin::new(root(), config, POLICY_VERSION, Default::default()).unwrap();
    let revision = twin.active_revision().id();
    let result = run(&mut twin);
    let generation = twin.generation();
    let original = format!("{:?}", twin.configuration().boundaries.entries());
    twin.add_region(BranchInterval::new(0, 0.2, 0.8).unwrap())
        .unwrap();
    let pending = twin.prepare_simulation().unwrap();
    assert!(
        twin.apply_interventions(&engine(), &[resection(0.00007, 1.0)])
            .is_err()
    );
    assert!(
        twin.apply_interventions_validated(&engine(), &[resection(0.02513, 1.0)], |_| Err(
            Error::InvalidInput("rejected scientific candidate")
        ))
        .is_err()
    );
    assert_eq!(twin.active_revision().id(), revision);
    assert_eq!(twin.revision_ids().len(), 1);
    assert_eq!(twin.generation(), generation);
    assert_eq!(twin.regions().count(), 1);
    assert_eq!(
        format!("{:?}", twin.configuration().boundaries.entries()),
        original
    );
    assert!(Arc::ptr_eq(twin.latest_result().unwrap(), &result));
    assert!(!pending.is_cancelled());
    twin.commit_simulation(pending.execute(request())).unwrap();
    // A coupled model cannot silently discard its entire arterial exchange.
    let mut coupled = DigitalTwin::new(
        root(),
        closed_configuration(),
        POLICY_VERSION,
        Default::default(),
    )
    .unwrap();
    let original = coupled.active_revision().id();
    assert!(
        coupled
            .apply_interventions(
                &engine(),
                &[resection(0.02513, 1.0), resection(0.01487, -1.0)]
            )
            .is_err()
    );
    assert_eq!(coupled.active_revision().id(), original);
}
#[test]
fn reconfiguration_updates_saved_surviving_conditions_without_reopening_sealed_cuts() {
    let mut twin = twin(Default::default());
    let root = twin.active_revision().id();
    let revised = twin
        .apply_interventions(&engine(), &[resection(0.02513, 1.0)])
        .unwrap();
    let pending = twin.prepare_simulation().unwrap();
    assert!(twin.reconfigure(configuration()).is_err());
    assert!(twin.reconfigure(closed_configuration()).is_err());
    let mut coupled = DigitalTwin::new(
        self::root(),
        closed_configuration(),
        POLICY_VERSION,
        Default::default(),
    )
    .unwrap();
    coupled
        .apply_interventions(&engine(), &[resection(0.02513, 1.0)])
        .unwrap();
    assert!(matches!(
        twin.reconfigure(coupled.configuration().clone()),
        Err(TwinError::Model(Error::InvalidInput(
            "select a revision with all original terminals before changing circulation mode"
        )))
    ));
    assert!(
        twin.configuration()
            .for_revision(twin.active_revision(), twin.revision(root).unwrap())
            .is_err()
    );
    assert!(!pending.is_cancelled());
    let mut changed = twin.configuration().clone();
    let mut entries = changed
        .boundaries
        .entries()
        .iter()
        .map(|(p, c)| (*p, c.clone()))
        .collect::<Vec<_>>();
    entries
        .iter_mut()
        .find(|(p, _)| p.end == VesselEnd::Start)
        .unwrap()
        .1 = TerminalCondition::Flow(Waveform::new(vec![0.0, 0.01], vec![2e-8; 2], true).unwrap());
    changed.boundaries = BoundaryConditions::new(entries).unwrap();
    twin.reconfigure(changed).unwrap();
    assert!(pending.is_cancelled());
    twin.select_revision(root).unwrap();
    let TerminalCondition::Flow(w) = &twin.configuration().boundaries.entries()[&BranchPort {
        branch_id: 0,
        end: VesselEnd::Start,
    }] else {
        panic!("lost waveform")
    };
    assert_eq!(w.sample(Time::new::<second>(0.003)).unwrap(), 2e-8);
    assert!(matches!(
        twin.configuration().boundaries.entries()[&BranchPort {
            branch_id: 0,
            end: VesselEnd::End
        }],
        TerminalCondition::Rcr { .. }
    ));
    twin.reconfigure(closed_configuration()).unwrap();
    twin.select_revision(revised).unwrap();
    assert_eq!(twin.network().model_kind(), ModelKind::Coupled0d1d);
    run(&mut twin);
}

#[test]
fn observed_samples_are_exact_provisional_frames_and_reservations_are_ordered() {
    let mut twin = twin(Default::default());
    let job = twin.prepare_simulation().unwrap();
    let identity = job.identity();
    assert_eq!(twin.simulation_identity(), Some(identity));
    let mut observed = Vec::new();
    let completion = job.execute_observed(request(), |progress| {
        assert_eq!(progress.identity, identity);
        assert!(twin.latest_result().is_none());
        observed.push((progress.frame_index, progress.frame.clone()));
    });
    assert!(twin.latest_result().is_none());
    let result = twin.commit_simulation(completion).unwrap();
    assert_eq!(result.run_sequence, identity.run_sequence);
    assert_eq!(result.generation, identity.source_generation + 1);
    assert_eq!(observed.len(), result.frames.len());
    for ((index, observed), committed) in observed.iter().zip(&result.frames) {
        assert_eq!(*index, (observed.time_seconds / 0.002).round() as usize);
        assert_eq!(observed.time_seconds, committed.time_seconds);
        for (a, b) in observed.branches.iter().zip(&committed.branches) {
            assert_eq!(a.branch_id, b.branch_id);
            assert_eq!(a.inlet_pressure, b.inlet_pressure);
            assert_eq!(a.outlet_pressure, b.outlet_pressure);
            assert_eq!(a.inlet_flow, b.inlet_flow);
            assert_eq!(a.outlet_flow, b.outlet_flow);
            assert_eq!(a.lumen_volume, b.lumen_volume);
        }
    }
    let abandoned = twin.prepare_simulation().unwrap();
    let abandoned_id = abandoned.identity();
    twin.cancel_simulation();
    let next = twin.prepare_simulation().unwrap();
    assert!(next.identity().run_sequence > abandoned_id.run_sequence);
    assert_eq!(
        next.identity().source_generation,
        abandoned_id.source_generation
    );
}

#[test]
fn observed_run_cancellation_never_commits_its_emitted_frames() {
    let mut twin = twin(Default::default());
    let job = twin.prepare_simulation().unwrap();
    let cancellation = job.cancellation_handle();
    let mut indices = Vec::new();
    let completion = job.execute_observed(request(), |progress| {
        indices.push(progress.frame_index);
        if progress.frame_index == 1 {
            cancellation.cancel();
        }
    });
    assert_eq!(indices, vec![0, 1]);
    assert_eq!(
        completion.error(),
        Some(&TwinError::Model(Error::Cancelled))
    );
    assert!(twin.commit_simulation(completion).is_err());
    assert!(twin.latest_result().is_none());
    assert_eq!(twin.generation(), 0);
}
fn stent() -> Intervention {
    Intervention::Stent {
        interval: BranchInterval::new(0, 0.3, 0.7).unwrap(),
        target_radius: Length::new::<meter>(0.0018),
        blend: Length::new::<meter>(0.0),
        effective_wall: wall(1_200_000.0),
    }
}

#[test]
fn policy_gate_precedes_twin_creation_and_simulations_commit_with_identity() {
    assert!(matches!(
        DigitalTwin::new(
            root(),
            configuration(),
            "aggregate-only",
            Default::default()
        ),
        Err(TwinError::Model(Error::InvalidInput(_)))
    ));
    let mut twin = twin(Default::default());
    assert_eq!(twin.acknowledged_policy(), POLICY_VERSION);
    let first = run(&mut twin);
    assert_eq!(first.twin_id, twin.id());
    assert_eq!(first.anatomy_revision, twin.active_revision().id());
    assert_eq!(first.generation, twin.generation());
    assert_eq!(first.frames.len(), 6);
    assert_eq!(first.frames[0].time_seconds, 0.0);
    assert_eq!(first.frames.last().unwrap().time_seconds, 0.01);
    assert!(first.accepted_steps > 0 && first.summed_volume_balance_error_m3.abs() < 1e-17);
    assert!(
        first
            .frames
            .iter()
            .any(|f| f.branches[0].inlet_flow.value > 0.0)
    );
    let next_run = run(&mut twin);
    assert_eq!(next_run.frames[0].time_seconds, 0.01);
    assert_eq!(next_run.frames.last().unwrap().time_seconds, 0.02);
    assert_ne!(first.run_id, next_run.run_id);
    assert_eq!(first.frames.last().unwrap().time_seconds, 0.01);
}
#[test]
fn stenting_rebuilds_geometry_and_wall_state_and_rejects_finished_old_jobs() {
    let mut twin = twin(Default::default());
    let baseline = twin.active_revision().id();
    let baseline_volume = twin.network().network().vessel_volume().value;
    let old_result = run(&mut twin);
    twin.add_region(BranchInterval::new(0, 0.4, 0.6).unwrap())
        .unwrap();
    let job = twin.prepare_simulation().unwrap();
    assert!(matches!(twin.prepare_simulation(), Err(TwinError::Busy)));
    let old_completion = job.execute(request());
    assert!(old_completion.error().is_none());
    let revised = twin.apply_interventions(&engine(), &[stent()]).unwrap();
    assert_eq!(twin.active_revision().parent_id(), Some(baseline));
    assert_eq!(twin.revision_ids().len(), 2);
    assert!(twin.network().network().vessel_volume().value > baseline_volume);
    assert_eq!(twin.network().network().time_seconds(), 0.0);
    assert!(twin.latest_result().is_none());
    assert_eq!(twin.regions().count(), 0);
    assert!(matches!(
        twin.commit_simulation(old_completion),
        Err(TwinError::StaleSimulation)
    ));
    assert_eq!(old_result.anatomy_revision, baseline);
    let result = run(&mut twin);
    assert_eq!(result.anatomy_revision, revised);
    twin.select_revision(baseline).unwrap();
    assert_eq!(
        twin.network().network().vessel_volume().value,
        baseline_volume
    );
    assert_eq!(twin.network().network().time_seconds(), 0.0);
    assert!(twin.latest_result().is_none());
    twin.remove_revision(revised).unwrap();
    assert_eq!(twin.revision_ids(), vec![baseline]);
    assert!(twin.remove_revision(baseline).is_err());
}
#[test]
fn failed_revision_assembly_preserves_current_network_regions_and_live_job() {
    let mut config = configuration();
    config.assembly.minimum_segment_length = Length::new::<meter>(0.0001);
    let mut twin = DigitalTwin::new(root(), config, POLICY_VERSION, Default::default()).unwrap();
    let baseline = twin.active_revision().id();
    twin.add_region(BranchInterval::new(0, 0.2, 0.8).unwrap())
        .unwrap();
    let job = twin.prepare_simulation().unwrap();
    // The annotation is valid for anatomy, but this material interval is below
    // the explicitly chosen network resolution limit. No geometry moves.
    let action = Intervention::Stent {
        interval: BranchInterval::new(0, 0.4999, 0.5001).unwrap(),
        target_radius: Length::new::<meter>(0.0001),
        blend: Length::new::<meter>(0.0),
        effective_wall: wall(1_200_000.0),
    };
    assert!(matches!(
        twin.apply_interventions(&engine(), &[action]),
        Err(TwinError::Model(Error::InvalidInput(_)))
    ));
    assert_eq!(twin.active_revision().id(), baseline);
    assert_eq!(twin.generation(), 0);
    assert_eq!(twin.regions().count(), 1);
    assert!(!job.is_cancelled());
    assert_eq!(twin.revision_ids().len(), 1);
    twin.commit_simulation(job.execute(request())).unwrap();
    assert_eq!(twin.network().network().time_seconds(), 0.01);
}
#[test]
fn cancellation_reconfiguration_and_drop_invalidate_worker_snapshots() {
    let mut twin = twin(Default::default());
    let first = twin.prepare_simulation().unwrap();
    assert!(twin.cancel_simulation());
    assert!(first.is_cancelled());
    let completion = first.execute(request());
    assert!(matches!(
        completion.error(),
        Some(TwinError::Model(Error::Cancelled))
    ));
    assert!(matches!(
        twin.commit_simulation(completion),
        Err(TwinError::StaleSimulation)
    ));
    let next_run = twin.prepare_simulation().unwrap();
    let mut bad = configuration();
    bad.boundaries = BoundaryConditions::new(vec![]).unwrap();
    assert!(twin.reconfigure(bad).is_err());
    assert!(!next_run.is_cancelled());
    let mut changed = configuration();
    changed.assembly.maximum_segment_length = Length::new::<meter>(0.003);
    twin.reconfigure(changed).unwrap();
    assert!(next_run.is_cancelled());
    let third = twin.prepare_simulation().unwrap();
    drop(twin);
    assert!(third.is_cancelled());
}
#[test]
fn output_and_whole_run_step_budgets_rollback_all_intervals() {
    for limits in [
        TwinLimits {
            maximum_samples: 2,
            ..Default::default()
        },
        TwinLimits {
            maximum_solver_steps: 2,
            maximum_solver_attempts: 4,
            ..Default::default()
        },
    ] {
        let mut twin = twin(limits);
        let before = twin.network().network().stored_volume();
        let req = SimulationRequest {
            duration: Time::new::<second>(0.00001),
            sample_interval: Time::new::<second>(1e-6),
        };
        let completion = twin.prepare_simulation().unwrap().execute(req);
        assert!(matches!(
            completion.error(),
            Some(TwinError::Model(Error::ResourceLimit(_)))
        ));
        assert!(matches!(
            twin.commit_simulation(completion),
            Err(TwinError::Model(Error::ResourceLimit(_)))
        ));
        assert_eq!(twin.network().network().time_seconds(), 0.0);
        assert_eq!(twin.generation(), 0);
        assert_eq!(twin.network().network().stored_volume(), before);
        assert!(twin.latest_result().is_none());
        assert!(!twin.simulation_in_progress());
    }
}
#[test]
fn wrong_twin_commit_does_not_replace_its_reserved_job() {
    let mut a = twin(Default::default());
    let mut b = twin(Default::default());
    let a_job = a.prepare_simulation().unwrap();
    let b_job = b.prepare_simulation().unwrap();
    assert!(matches!(
        b.commit_simulation(a_job.execute(request())),
        Err(TwinError::StaleSimulation)
    ));
    assert!(b.simulation_in_progress());
    b.commit_simulation(b_job.execute(request())).unwrap();
    assert_eq!(b.latest_result().unwrap().twin_id, b.id());
    a.cancel_simulation();
}

fn closed_configuration() -> NetworkConfiguration {
    use hemo_core::uom::si::volume::cubic_meter;
    use hemo_solver_0d::circuit::{ClosedLoop, Compartment, Connection, Elastance, PressureLaw};
    let r = Resistance::from_si(1e10).unwrap();
    let c = CircuitConfiguration {
        model: ClosedLoop::new(
            vec![
                Compartment {
                    unstressed_volume: Volume::new::<cubic_meter>(0.0),
                    pressure_law: PressureLaw::Chamber {
                        elastance: Elastance {
                            minimum_pa_per_m3: 1e8,
                            maximum_pa_per_m3: 1.5e8,
                            period: Time::new::<second>(0.8),
                            active_fraction: 0.4,
                            phase: 0.0,
                        },
                    },
                },
                Compartment {
                    unstressed_volume: Volume::new::<cubic_meter>(1e-3),
                    pressure_law: PressureLaw::Vascular {
                        compliance: Compliance::from_si(1e-8).unwrap(),
                        reference_pressure: Pressure::new::<pascal>(10_000.0),
                    },
                },
            ],
            vec![Connection {
                from: 1,
                to: 0,
                forward_resistance: r,
                reverse_resistance: r,
            }],
        )
        .unwrap(),
        initial_volumes: vec![
            Volume::new::<cubic_meter>(1e-4),
            Volume::new::<cubic_meter>(1e-3),
        ],
        options: Default::default(),
    };
    NetworkConfiguration {
        boundaries: BoundaryConditions::closed_circulation(
            c,
            vec![
                (
                    BranchPort {
                        branch_id: 0,
                        end: VesselEnd::Start,
                    },
                    CircuitPort {
                        compartment: 0,
                        vessel_to_compartment: r,
                        compartment_to_vessel: r,
                    },
                ),
                (
                    BranchPort {
                        branch_id: 0,
                        end: VesselEnd::End,
                    },
                    CircuitPort {
                        compartment: 1,
                        vessel_to_compartment: r,
                        compartment_to_vessel: r,
                    },
                ),
            ],
        )
        .unwrap(),
        assembly: AssemblyOptions::default(),
    }
}
#[test]
fn closed_workers_commit_continue_reset_and_reject_stale_cardiac_state() {
    let mut twin = DigitalTwin::new(
        root(),
        closed_configuration(),
        POLICY_VERSION,
        TwinLimits::default(),
    )
    .unwrap();
    let initial = twin.network().frame().unwrap().circuit.unwrap();
    let root = twin.active_revision().id();
    let result = run(&mut twin);
    assert_eq!(result.model_kind, ModelKind::Coupled0d1d);
    assert!(result.total_circulation_volume_change_m3.unwrap().abs() < 1e-16);
    let last = result.frames.last().unwrap().circuit.as_ref().unwrap();
    assert_ne!(initial.volumes, last.volumes);
    let continued = run(&mut twin);
    assert_eq!(continued.frames[0].time_seconds, 0.01);
    assert_eq!(
        continued.frames[0].circuit.as_ref().unwrap().volumes,
        last.volumes
    );
    let stale = twin.prepare_simulation().unwrap().execute(request());
    twin.apply_interventions(
        &engine(),
        &[Intervention::Occlude {
            branch_id: 0,
            restriction: FlowRestriction::ResistanceMultiplier(2.0),
        }],
    )
    .unwrap();
    assert!(matches!(
        twin.commit_simulation(stale),
        Err(TwinError::StaleSimulation)
    ));
    assert_eq!(twin.network().network().time_seconds(), 0.0);
    assert_eq!(
        twin.network().frame().unwrap().circuit.unwrap().volumes,
        initial.volumes
    );
    run(&mut twin);
    twin.select_revision(root).unwrap();
    assert_eq!(
        twin.network().frame().unwrap().circuit.unwrap().volumes,
        initial.volumes
    );
    assert_eq!(twin.network().network().time_seconds(), 0.0);
}
#[test]
fn closed_cancellation_and_compartment_output_budget_preserve_both_states() {
    for limits in [
        TwinLimits::default(),
        TwinLimits {
            maximum_frame_records: 7,
            ..Default::default()
        },
        TwinLimits {
            maximum_solver_steps: 1,
            ..Default::default()
        },
    ] {
        let mut twin =
            DigitalTwin::new(root(), closed_configuration(), POLICY_VERSION, limits).unwrap();
        let before = twin.network().frame().unwrap();
        let job = twin.prepare_simulation().unwrap();
        let cancel = job.cancellation_handle();
        let completion = job.execute_observed(request(), |p| {
            if p.frame_index == 1 {
                cancel.cancel();
            }
        });
        assert!(completion.error().is_some());
        assert!(twin.commit_simulation(completion).is_err());
        assert_eq!(twin.generation(), 0);
        let after = twin.network().frame().unwrap();
        assert_eq!(after.time_seconds, before.time_seconds);
        assert_eq!(
            after.circuit.unwrap().volumes,
            before.circuit.unwrap().volumes
        );
        assert_eq!(
            after.branches[0].lumen_volume,
            before.branches[0].lumen_volume
        );
    }
}
#[test]
fn closed_assembly_rejects_missing_ports_and_invalid_reconfiguration_atomically() {
    let mut twin = DigitalTwin::new(
        root(),
        closed_configuration(),
        POLICY_VERSION,
        TwinLimits::default(),
    )
    .unwrap();
    let job = twin.prepare_simulation().unwrap();
    let mut bad = closed_configuration();
    // Prescribed construction cannot silently accept ports with no circuit.
    let entry = bad.boundaries.entries().iter().next().unwrap();
    assert!(BoundaryConditions::new(vec![(*entry.0, entry.1.clone())]).is_err());
    bad.boundaries = BoundaryConditions::new(vec![]).unwrap();
    assert!(twin.reconfigure(bad).is_err());
    assert!(!job.is_cancelled());
    twin.commit_simulation(job.execute(request())).unwrap();
    assert_eq!(twin.network().model_kind(), ModelKind::Coupled0d1d);
}

fn bypass_for(twin: &DigitalTwin) -> Intervention {
    use hemo_intervene::graft::{BypassPlan, LandingSite};
    let graph = twin.active_revision().centerlines();
    let a = graph.sample(0, 0.25).unwrap().position_m;
    let b = graph.sample(0, 0.75).unwrap().position_m;
    Intervention::BypassGraft {
        plan: BypassPlan {
            proximal: LandingSite {
                branch_id: 0,
                normalized_s: 0.25,
            },
            distal: LandingSite {
                branch_id: 0,
                normalized_s: 0.75,
            },
            control_points_m: [
                a + Vector3::new(0.012, 0.0, 0.0),
                b + Vector3::new(0.012, 0.0, 0.0),
            ],
            lumen_radius: Length::new::<meter>(0.0005),
        },
        effective_wall: wall(600_000.0),
    }
}
#[test]
fn bypass_commits_a_flowing_loop_and_remaps_boundaries_across_revision_selection() {
    for config in [configuration(), closed_configuration()] {
        let mut twin =
            DigitalTwin::new(root(), config, POLICY_VERSION, Default::default()).unwrap();
        let root = twin.active_revision().id();
        let initial_circuit = twin.network().frame().unwrap().circuit.map(|c| c.volumes);
        let baseline = run(&mut twin);
        let region = twin
            .add_region(BranchInterval::new(0, 0.2, 0.8).unwrap())
            .unwrap();
        let job = twin.prepare_simulation().unwrap();
        let action = bypass_for(&twin);
        let revision = twin.apply_interventions(&engine(), &[action]).unwrap();
        assert!(job.is_cancelled());
        assert!(twin.latest_result().is_none());
        assert!(!twin.remove_region(region));
        assert_eq!(twin.network().network().time_seconds(), 0.0);
        assert_eq!(
            twin.network().frame().unwrap().circuit.map(|c| c.volumes),
            initial_circuit
        );
        assert!(matches!(
            twin.commit_simulation(job.execute(request())),
            Err(TwinError::StaleSimulation)
        ));
        assert_eq!(baseline.anatomy_revision, root);
        let d = twin
            .active_revision()
            .history()
            .last()
            .unwrap()
            .bypass
            .as_ref()
            .unwrap();
        let graft = d.graft_branch_id;
        let distal = d.branch_correspondence.map_port(0, true).unwrap();
        assert_ne!(distal, 0);
        assert!(
            twin.configuration()
                .boundaries
                .entries()
                .contains_key(&BranchPort {
                    branch_id: distal,
                    end: VesselEnd::End
                })
        );
        let revised = run(&mut twin);
        assert_eq!(revised.anatomy_revision, revision);
        assert!(revised.frames.iter().all(|f| f.branches.len() == 4));
        assert!(revised.frames.iter().any(|f| {
            f.branches
                .iter()
                .any(|b| b.branch_id == graft && b.inlet_flow.value.abs() > 1e-14)
        }));
        let pending = twin.prepare_simulation().unwrap();
        let stent = Intervention::Stent {
            interval: BranchInterval::new(graft, 0.2, 0.8).unwrap(),
            target_radius: Length::new::<meter>(0.0008),
            blend: Length::new::<meter>(0.0),
            effective_wall: wall(900_000.0),
        };
        let limited = InterventionEngine::new(
            &CpuDeformer,
            &VoronoiCenterlines,
            RevisionOptions {
                topology_refresh: TopologyRefreshOptions {
                    maximum_projection_work: 1,
                    ..Default::default()
                },
                ..Default::default()
            },
        )
        .unwrap();
        assert!(
            twin.apply_interventions(&limited, std::slice::from_ref(&stent))
                .is_err()
        );
        assert_eq!(twin.active_revision().id(), revision);
        assert!(Arc::ptr_eq(twin.latest_result().unwrap(), &revised));
        assert!(!pending.is_cancelled());
        let expanded = twin.apply_interventions(&engine(), &[stent]).unwrap();
        assert!(pending.is_cancelled());
        assert!(twin.latest_result().is_none());
        assert_eq!(
            twin.network().frame().unwrap().circuit.map(|c| c.volumes),
            initial_circuit
        );
        let after_expansion = run(&mut twin);
        assert_eq!(after_expansion.anatomy_revision, expanded);
        assert!(after_expansion.frames.iter().all(|f| f.branches.len() == 4));
        twin.select_revision(root).unwrap();
        assert_eq!(twin.configuration().boundaries.entries().len(), 2);
        assert!(
            twin.configuration()
                .boundaries
                .entries()
                .keys()
                .all(|p| p.branch_id == 0)
        );
        assert_eq!(
            twin.network().frame().unwrap().circuit.map(|c| c.volumes),
            initial_circuit
        );
        twin.select_revision(revision).unwrap();
        assert!(
            twin.configuration()
                .boundaries
                .entries()
                .contains_key(&BranchPort {
                    branch_id: distal,
                    end: VesselEnd::End
                })
        );
    }
}
#[test]
fn bypass_assembly_and_owner_validation_failures_preserve_results_regions_and_workers() {
    let mut twin = twin(Default::default());
    let mut config = twin.configuration().clone();
    config.assembly.maximum_segments = twin.network().network().segments().len();
    twin.reconfigure(config).unwrap();
    let result = run(&mut twin);
    let original = twin.active_revision().id();
    let generation = twin.generation();
    twin.add_region(BranchInterval::new(0, 0.2, 0.8).unwrap())
        .unwrap();
    let job = twin.prepare_simulation().unwrap();
    let action = bypass_for(&twin);
    assert!(matches!(
        twin.apply_interventions(&engine(), std::slice::from_ref(&action)),
        Err(TwinError::Model(Error::ResourceLimit(_)))
    ));
    assert!(matches!(
        twin.apply_interventions_validated(&engine(), &[action], |_| Err(Error::InvalidInput(
            "rejected scientific candidate"
        ))),
        Err(TwinError::Model(Error::InvalidInput(
            "rejected scientific candidate"
        )))
    ));
    assert_eq!(twin.active_revision().id(), original);
    assert_eq!(twin.generation(), generation);
    assert!(Arc::ptr_eq(twin.latest_result().unwrap(), &result));
    assert_eq!(twin.regions().count(), 1);
    assert!(!job.is_cancelled());
    assert!(
        twin.configuration()
            .boundaries
            .entries()
            .keys()
            .all(|p| p.branch_id == 0)
    );
    twin.commit_simulation(job.execute(request())).unwrap();
}

#[test]
fn comparison_runs_isolated_reset_scenarios_with_matched_terminals() {
    let mut source = twin(Default::default());
    let old_result = run(&mut source);
    let old_generation = source.generation();
    let old_revision = source.active_revision().id();
    let old_time = source.network().network().time_seconds();
    let old_ticket = source.prepare_simulation().unwrap();
    let baseline_control = source
        .prepare_comparison(&engine(), &[])
        .unwrap()
        .execute(request())
        .unwrap();
    assert_eq!(baseline_control.source_twin, source.id());
    assert_eq!(baseline_control.source_revision, old_revision);
    assert_eq!(baseline_control.source_generation, old_generation);
    assert_eq!(baseline_control.window_start_s, 0.0);
    assert_eq!(baseline_control.window_end_s, 0.01);
    assert_eq!(baseline_control.candidate_revision.id(), old_revision);
    assert_eq!(baseline_control.terminals.len(), 2);
    for terminal in &baseline_control.terminals {
        assert_eq!(terminal.pressure_change_pa, 0.0);
        assert_eq!(terminal.outward_flow_change_m3_s, 0.0);
    }
    let change = Intervention::Occlude {
        branch_id: 0,
        restriction: FlowRestriction::ResistanceMultiplier(10.0),
    };
    let comparison = source
        .prepare_comparison(&engine(), &[change])
        .unwrap()
        .execute(request())
        .unwrap();
    assert_ne!(comparison.candidate_revision.id(), old_revision);
    assert_eq!(
        comparison.candidate_revision.parent_id(),
        Some(old_revision)
    );
    assert_eq!(
        comparison.candidate_revision.history().len(),
        source.active_revision().history().len() + 1
    );
    assert_eq!(
        comparison.baseline.frames.len(),
        comparison.candidate.frames.len()
    );
    assert!(
        comparison
            .terminals
            .iter()
            .any(|t| t.pressure_change_pa.abs() > 1e-6)
    );
    // Independently integrate endpoint observations with an outward-flow convention.
    for terminal in &comparison.terminals {
        let mean = |frames: &[NetworkFrame], branch_id, at_end| {
            let mut sum = [0.0, 0.0];
            for pair in frames.windows(2) {
                let value = |frame: &NetworkFrame| {
                    let branch = frame
                        .branches
                        .iter()
                        .find(|b| b.branch_id == branch_id)
                        .unwrap();
                    if at_end {
                        [branch.outlet_pressure.value, branch.outlet_flow.value]
                    } else {
                        [branch.inlet_pressure.value, -branch.inlet_flow.value]
                    }
                };
                let a = value(&pair[0]);
                let b = value(&pair[1]);
                let dt = pair[1].time_seconds - pair[0].time_seconds;
                for k in 0..2 {
                    sum[k] += 0.5 * dt * (a[k] + b[k]);
                }
            }
            sum.map(|x| x / 0.01)
        };
        let a = mean(
            &comparison.baseline.frames,
            terminal.baseline_branch,
            terminal.baseline_at_end,
        );
        let b = mean(
            &comparison.candidate.frames,
            terminal.candidate_branch,
            terminal.candidate_at_end,
        );
        assert!((terminal.pressure_change_pa - (b[0] - a[0])).abs() < 1e-9);
        assert!((terminal.outward_flow_change_m3_s - (b[1] - a[1])).abs() < 1e-18);
    }
    assert_eq!(source.generation(), old_generation);
    assert_eq!(source.active_revision().id(), old_revision);
    assert_eq!(source.network().network().time_seconds(), old_time);
    assert!(Arc::ptr_eq(source.latest_result().unwrap(), &old_result));
    assert!(source.simulation_in_progress());
    assert!(!old_ticket.is_cancelled());
    source.cancel_simulation();
}

#[test]
fn discrete_uncertainty_uses_named_probabilities_and_validates_study() {
    use hemo_twin_state::uncertainty::{ScenarioProbability, analyze_discrete_study};
    let source = twin(Default::default());
    let mut study = source
        .prepare_comparison_study(
            &engine(),
            &[],
            vec![
                pressure_scenario("low", 9_000.0),
                pressure_scenario("middle", 10_000.0),
                pressure_scenario("high", 12_000.0),
            ],
        )
        .unwrap()
        .execute(request())
        .unwrap();
    let real_weights = [
        ScenarioProbability {
            name: "high".into(),
            probability: 0.5,
        },
        ScenarioProbability {
            name: "low".into(),
            probability: 0.2,
        },
        ScenarioProbability {
            name: "middle".into(),
            probability: 0.3,
        },
    ];
    let real_analysis = analyze_discrete_study(&study, &real_weights).unwrap();
    for summary in &real_analysis.terminals {
        let expected: f64 = study
            .scenarios
            .iter()
            .zip([0.2, 0.3, 0.5])
            .map(|(scenario, probability)| {
                probability
                    * scenario
                        .comparison
                        .terminals
                        .iter()
                        .find(|terminal| terminal.terminal == summary.terminal)
                        .unwrap()
                        .pressure_change_pa
            })
            .sum();
        assert!(
            (summary.pressure_change_pa.mean - expected).abs() < 1e-10 * expected.abs().max(1.0)
        );
    }
    // Use known values on real study results, independently of solver output.
    for (scenario, value) in study.scenarios.iter_mut().zip([-2.0, 0.0, 4.0]) {
        for terminal in &mut scenario.comparison.terminals {
            terminal.pressure_change_pa = value;
            terminal.outward_flow_change_m3_s = 2.0 * value;
        }
    }
    let weight = |name: &str, probability| ScenarioProbability {
        name: name.into(),
        probability,
    };
    // Deliberately provide the weights in a different order from the study.
    let probabilities = [
        weight("high", 0.5),
        weight("low", 0.2),
        weight("middle", 0.3),
    ];
    let result = analyze_discrete_study(&study, &probabilities).unwrap();
    assert!(!result.terminals.is_empty());
    for terminal in result.terminals {
        let p = terminal.pressure_change_pa;
        assert!((p.mean - 1.6).abs() < 1e-14);
        assert!((p.standard_deviation - 6.24_f64.sqrt()).abs() < 1e-14);
        assert_eq!((p.quantile_05, p.median, p.quantile_95), (-2.0, 0.0, 4.0));
        assert_eq!(p.probability_positive, 0.5);
        assert!((terminal.outward_flow_change_m3_s.mean - 3.2).abs() < 1e-14);
    }
    assert!(
        analyze_discrete_study(
            &study,
            &[weight("low", 1.0), weight("low", 0.0), weight("high", 0.0)]
        )
        .is_err()
    );
    assert!(
        analyze_discrete_study(
            &study,
            &[
                weight("low", 0.2),
                weight("middle", 0.3),
                weight("other", 0.5)
            ]
        )
        .is_err()
    );
    assert!(
        analyze_discrete_study(
            &study,
            &[
                weight("low", f64::NAN),
                weight("middle", 0.3),
                weight("high", 0.7)
            ]
        )
        .is_err()
    );
    assert!(
        analyze_discrete_study(
            &study,
            &[
                weight("low", 0.2),
                weight("middle", 0.3),
                weight("high", 0.4)
            ]
        )
        .is_err()
    );
    let concentrated = analyze_discrete_study(
        &study,
        &[
            weight("low", 0.0),
            weight("middle", 1.0),
            weight("high", 0.0),
        ],
    )
    .unwrap();
    let p = concentrated.terminals[0].pressure_change_pa;
    assert_eq!(
        (
            p.mean,
            p.standard_deviation,
            p.quantile_05,
            p.median,
            p.quantile_95,
            p.probability_positive
        ),
        (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    );
    study.scenarios[1].comparison.terminals[0].pressure_change_pa = f64::INFINITY;
    assert!(analyze_discrete_study(&study, &probabilities).is_err());
    study.scenarios[1].comparison.terminals[0].pressure_change_pa = 0.0;
    study.scenarios[1].comparison.terminals.pop();
    assert!(analyze_discrete_study(&study, &probabilities).is_err());
}

#[test]
fn comparison_study_preserves_one_revision_and_reports_observed_ranges() {
    let mut source = twin(Default::default());
    let previous = run(&mut source);
    let generation = source.generation();
    let pending = source.prepare_simulation().unwrap();
    let action = Intervention::Occlude {
        branch_id: 0,
        restriction: FlowRestriction::ResistanceMultiplier(10.0),
    };
    let study = source
        .prepare_comparison_study(
            &engine(),
            std::slice::from_ref(&action),
            vec![
                pressure_scenario("low", 9_000.0),
                pressure_scenario("middle", 10_000.0),
                pressure_scenario("high", 12_000.0),
            ],
        )
        .unwrap()
        .execute(request())
        .unwrap();
    assert_eq!(
        study
            .scenarios
            .iter()
            .map(|s| s.name.as_str())
            .collect::<Vec<_>>(),
        ["low", "middle", "high"]
    );
    let first = &study.scenarios[0].comparison;
    assert_eq!(first.source_twin, source.id());
    assert_eq!(first.source_generation, generation);
    assert_ne!(first.candidate_revision.id(), first.baseline_revision.id());
    for scenario in &study.scenarios {
        assert_eq!(
            scenario.comparison.candidate_revision.id(),
            first.candidate_revision.id()
        );
        assert_eq!(scenario.comparison.source_revision, first.source_revision);
        assert_eq!(scenario.comparison.window_start_s, first.window_start_s);
        assert_eq!(scenario.comparison.window_end_s, first.window_end_s);
        let separate = source
            .prepare_comparison_with_configuration(
                &engine(),
                std::slice::from_ref(&action),
                scenario.comparison.configuration.clone(),
            )
            .unwrap()
            .execute(request())
            .unwrap();
        for terminal in &scenario.comparison.terminals {
            let reference = separate
                .terminals
                .iter()
                .find(|t| t.terminal == terminal.terminal)
                .unwrap();
            assert_eq!(
                terminal.baseline_mean_pressure_pa,
                reference.baseline_mean_pressure_pa
            );
            assert_eq!(
                terminal.candidate_mean_pressure_pa,
                reference.candidate_mean_pressure_pa
            );
            assert_eq!(
                terminal.baseline_mean_outward_flow_m3_s,
                reference.baseline_mean_outward_flow_m3_s
            );
            assert_eq!(
                terminal.candidate_mean_outward_flow_m3_s,
                reference.candidate_mean_outward_flow_m3_s
            );
        }
    }
    assert_eq!(study.terminal_ranges.len(), first.terminals.len());
    for range in &study.terminal_ranges {
        let values: Vec<_> = study
            .scenarios
            .iter()
            .map(|s| {
                s.comparison
                    .terminals
                    .iter()
                    .find(|t| t.terminal == range.terminal)
                    .unwrap()
            })
            .collect();
        let pressure: Vec<_> = values.iter().map(|t| t.pressure_change_pa).collect();
        let flow: Vec<_> = values.iter().map(|t| t.outward_flow_change_m3_s).collect();
        assert_eq!(
            range.minimum_pressure_change_pa,
            pressure.iter().copied().reduce(f64::min).unwrap()
        );
        assert_eq!(
            range.maximum_pressure_change_pa,
            pressure.iter().copied().reduce(f64::max).unwrap()
        );
        assert_eq!(
            range.minimum_outward_flow_change_m3_s,
            flow.iter().copied().reduce(f64::min).unwrap()
        );
        assert_eq!(
            range.maximum_outward_flow_change_m3_s,
            flow.iter().copied().reduce(f64::max).unwrap()
        );
    }
    assert!(
        study.scenarios[0]
            .comparison
            .terminals
            .iter()
            .zip(&study.scenarios[2].comparison.terminals)
            .any(|(a, b)| (a.baseline_mean_pressure_pa - b.baseline_mean_pressure_pa).abs() > 1.0)
    );
    assert_eq!(source.generation(), generation);
    assert!(Arc::ptr_eq(source.latest_result().unwrap(), &previous));
    assert!(!pending.is_cancelled());
    source.cancel_simulation();
}

#[test]
fn comparison_study_rejects_invalid_inputs_and_has_no_partial_result() {
    let source = twin(Default::default());
    let validations = std::cell::Cell::new(0);
    let denied = source.prepare_comparison_study_validated(
        &engine(),
        &[],
        vec![
            pressure_scenario("one", 9_000.0),
            pressure_scenario("two", 10_000.0),
        ],
        |baseline, candidate| {
            validations.set(validations.get() + 1);
            assert_eq!(baseline.id(), candidate.id());
            Err(Error::InvalidInput("study denied"))
        },
    );
    assert!(matches!(
        denied,
        Err(TwinError::Model(Error::InvalidInput("study denied")))
    ));
    assert_eq!(validations.get(), 1);
    assert!(!source.simulation_in_progress());
    let accepted = source
        .prepare_comparison_study_validated(
            &engine(),
            &[],
            vec![
                pressure_scenario("one", 9_000.0),
                pressure_scenario("two", 10_000.0),
            ],
            |_, _| {
                validations.set(validations.get() + 1);
                Ok(())
            },
        )
        .unwrap();
    assert_eq!(validations.get(), 2);
    accepted.cancellation_handle().cancel();
    drop(accepted);
    assert!(
        source
            .prepare_comparison_study(&engine(), &[], vec![])
            .is_err()
    );
    assert!(
        source
            .prepare_comparison_study(
                &engine(),
                &[],
                (0..=MAX_ASSUMPTION_SCENARIOS)
                    .map(|i| pressure_scenario(&format!("case{i}"), 10_000.0))
                    .collect()
            )
            .is_err()
    );
    assert!(
        source
            .prepare_comparison_study(
                &engine(),
                &[],
                vec![
                    pressure_scenario("same", 9_000.0),
                    pressure_scenario("same", 10_000.0)
                ]
            )
            .is_err()
    );
    assert!(
        source
            .prepare_comparison_study(
                &engine(),
                &[],
                vec![pressure_scenario("bad name", 10_000.0)]
            )
            .is_err()
    );
    let mut invalid = pressure_scenario("invalid", 10_000.0);
    invalid.configuration.boundaries = BoundaryConditions::new(vec![]).unwrap();
    assert!(
        source
            .prepare_comparison_study(
                &engine(),
                &[],
                vec![pressure_scenario("valid", 10_000.0), invalid]
            )
            .is_err()
    );
    let job = source
        .prepare_comparison_study(
            &engine(),
            &[],
            vec![
                pressure_scenario("one", 9_000.0),
                pressure_scenario("two", 10_000.0),
            ],
        )
        .unwrap();
    let cancel = job.cancellation_handle();
    cancel.cancel();
    assert!(cancel.is_cancelled());
    assert!(matches!(
        job.execute(request()),
        Err(TwinError::Model(Error::Cancelled))
    ));
    let control = source
        .prepare_comparison_study(
            &engine(),
            &[],
            vec![
                pressure_scenario("open", 10_000.0),
                AssumptionScenario {
                    name: "closed".to_owned(),
                    configuration: closed_configuration(),
                },
            ],
        )
        .unwrap()
        .execute(request())
        .unwrap();
    assert_eq!(
        control.scenarios[0].comparison.baseline.model_kind,
        ModelKind::Wave1d
    );
    assert_eq!(
        control.scenarios[1].comparison.baseline.model_kind,
        ModelKind::Coupled0d1d
    );
    assert!(
        control
            .terminal_ranges
            .iter()
            .all(|range| range.minimum_pressure_change_pa == 0.0
                && range.maximum_pressure_change_pa == 0.0
                && range.minimum_outward_flow_change_m3_s == 0.0
                && range.maximum_outward_flow_change_m3_s == 0.0)
    );
    let limited = twin(TwinLimits {
        maximum_solver_steps: 2,
        maximum_solver_attempts: 4,
        ..Default::default()
    });
    let job = limited
        .prepare_comparison_study(
            &engine(),
            &[],
            vec![
                pressure_scenario("one", 9_000.0),
                pressure_scenario("two", 10_000.0),
            ],
        )
        .unwrap();
    assert!(matches!(
        job.execute(request()),
        Err(TwinError::Model(Error::ResourceLimit(_)))
    ));
    // Calibrate a budget that admits the ordinary scenario, then make the
    // second scenario's mesh finer so it exceeds that same per-run budget.
    let ordinary = source
        .prepare_comparison_with_configuration(&engine(), &[], configuration())
        .unwrap()
        .execute(request())
        .unwrap();
    let budget = ordinary
        .baseline
        .accepted_steps
        .max(ordinary.candidate.accepted_steps)
        + 1;
    let bounded = twin(TwinLimits {
        maximum_solver_steps: budget,
        ..Default::default()
    });
    bounded
        .prepare_comparison_with_configuration(&engine(), &[], configuration())
        .unwrap()
        .execute(request())
        .unwrap();
    let mut finer = pressure_scenario("finer", 10_000.0);
    finer.configuration.assembly.target_cell_length = Length::new::<meter>(0.0001);
    let later_failure = bounded
        .prepare_comparison_study(
            &engine(),
            &[],
            vec![pressure_scenario("ordinary", 10_000.0), finer],
        )
        .unwrap();
    assert!(matches!(
        later_failure.execute(request()),
        Err(TwinError::Model(Error::ResourceLimit(_)))
    ));
    assert_eq!(source.generation(), 0);
    assert!(source.latest_result().is_none());
}

#[test]
fn comparison_can_vary_matched_assumptions_without_changing_source() {
    let mut source = twin(Default::default());
    let original_result = run(&mut source);
    let original_generation = source.generation();
    let original_config = format!("{:?}", source.configuration());
    let ticket = source.prepare_simulation().unwrap();
    let mut varied = source.configuration().clone();
    let conditions = varied
        .boundaries
        .entries()
        .iter()
        .map(|(&port, condition)| {
            let mut condition = condition.clone();
            if let TerminalCondition::Rcr {
                parameters,
                initial_capacitor_pressure,
            } = &mut condition
            {
                parameters.venous_pressure = Pressure::new::<pascal>(12_000.0);
                *initial_capacitor_pressure = Pressure::new::<pascal>(12_000.0);
            }
            (port, condition)
        })
        .collect();
    varied.boundaries = BoundaryConditions::new(conditions).unwrap();
    let varied_debug = format!("{varied:?}");
    assert_ne!(varied_debug, original_config);
    let control = source
        .prepare_comparison_with_configuration(&engine(), &[], varied.clone())
        .unwrap()
        .execute(request())
        .unwrap();
    assert_eq!(format!("{:?}", control.configuration), varied_debug);
    assert_eq!(control.source_twin, source.id());
    assert_eq!(control.source_generation, original_generation);
    assert!(
        control
            .terminals
            .iter()
            .all(|t| t.pressure_change_pa == 0.0 && t.outward_flow_change_m3_s == 0.0)
    );
    let action = Intervention::Occlude {
        branch_id: 0,
        restriction: FlowRestriction::ResistanceMultiplier(10.0),
    };
    let baseline = source
        .prepare_comparison(&engine(), std::slice::from_ref(&action))
        .unwrap()
        .execute(request())
        .unwrap();
    let alternate = source
        .prepare_comparison_with_configuration(&engine(), &[action], varied)
        .unwrap()
        .execute(request())
        .unwrap();
    assert_eq!(format!("{:?}", baseline.configuration), original_config);
    assert!(
        baseline
            .terminals
            .iter()
            .zip(&alternate.terminals)
            .any(|(a, b)| (a.baseline_mean_pressure_pa - b.baseline_mean_pressure_pa).abs() > 1.0)
    );
    assert!(
        alternate
            .terminals
            .iter()
            .any(|t| t.pressure_change_pa.abs() > 1e-6)
    );
    let closed_control = source
        .prepare_comparison_with_configuration(&engine(), &[], closed_configuration())
        .unwrap()
        .execute(request())
        .unwrap();
    assert_eq!(closed_control.baseline.model_kind, ModelKind::Coupled0d1d);
    assert_eq!(closed_control.candidate.model_kind, ModelKind::Coupled0d1d);
    assert!(
        closed_control
            .terminals
            .iter()
            .all(|t| t.pressure_change_pa == 0.0 && t.outward_flow_change_m3_s == 0.0)
    );
    let mut invalid = source.configuration().clone();
    invalid.boundaries = BoundaryConditions::new(vec![]).unwrap();
    assert!(
        source
            .prepare_comparison_with_configuration(&engine(), &[], invalid)
            .is_err()
    );
    assert_eq!(source.generation(), original_generation);
    assert_eq!(format!("{:?}", source.configuration()), original_config);
    assert!(Arc::ptr_eq(
        source.latest_result().unwrap(),
        &original_result
    ));
    assert!(!ticket.is_cancelled());
    source.cancel_simulation();
}

#[test]
fn comparison_rejects_changed_external_terminals_and_preserves_source_on_failure() {
    let source = twin(Default::default());
    assert!(matches!(
        source.prepare_comparison(&engine(), &[resection(0.02513, 1.0)]),
        Err(TwinError::Model(Error::InvalidInput(
            "comparison terminal identities changed"
        )))
    ));
    assert_eq!(source.generation(), 0);
    assert_eq!(source.network().network().time_seconds(), 0.0);
    let comparison = source.prepare_comparison(&engine(), &[]).unwrap();
    comparison.cancellation_handle().cancel();
    assert!(matches!(
        comparison.execute(request()),
        Err(TwinError::Model(Error::Cancelled))
    ));
    let limited = twin(TwinLimits {
        maximum_solver_steps: 2,
        maximum_solver_attempts: 4,
        ..Default::default()
    });
    let comparison = limited.prepare_comparison(&engine(), &[]).unwrap();
    assert!(matches!(
        comparison.execute(request()),
        Err(TwinError::Model(Error::ResourceLimit(_)))
    ));
    assert_eq!(limited.generation(), 0);
    assert_eq!(limited.network().network().time_seconds(), 0.0);
    assert!(limited.latest_result().is_none());
}

#[test]
fn comparison_uses_the_same_closed_circuit_initial_state_and_keeps_both_ledgers() {
    let source = DigitalTwin::new(
        root(),
        closed_configuration(),
        POLICY_VERSION,
        TwinLimits::default(),
    )
    .unwrap();
    let comparison = source
        .prepare_comparison(
            &engine(),
            &[Intervention::Occlude {
                branch_id: 0,
                restriction: FlowRestriction::ResistanceMultiplier(2.0),
            }],
        )
        .unwrap()
        .execute(request())
        .unwrap();
    assert_eq!(comparison.baseline.model_kind, ModelKind::Coupled0d1d);
    assert_eq!(comparison.candidate.model_kind, ModelKind::Coupled0d1d);
    assert!(
        comparison
            .terminals
            .iter()
            .any(|t| t.pressure_change_pa.abs() > 1e-8)
    );
    let baseline_initial = comparison.baseline.frames[0].circuit.as_ref().unwrap();
    let candidate_initial = comparison.candidate.frames[0].circuit.as_ref().unwrap();
    assert_eq!(baseline_initial.volumes, candidate_initial.volumes);
    assert_eq!(baseline_initial.pressures, candidate_initial.pressures);
    assert!(
        comparison
            .baseline
            .total_circulation_volume_change_m3
            .unwrap()
            .abs()
            < 1e-16
    );
    assert!(
        comparison
            .candidate
            .total_circulation_volume_change_m3
            .unwrap()
            .abs()
            < 1e-16
    );
    assert_eq!(
        comparison.baseline.frames.last().unwrap().time_seconds,
        0.01
    );
    assert_eq!(
        comparison.candidate.frames.last().unwrap().time_seconds,
        0.01
    );
    assert_eq!(source.generation(), 0);
    assert!(source.latest_result().is_none());
}
