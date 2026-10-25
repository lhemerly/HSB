use hemo_core::uom::si::{length::meter, pressure::pascal, time::second};
use hemo_core::{
    boundary::{Compliance, FlowRestriction, Resistance, WindkesselRcr},
    wall::ElasticWall,
    waveform::Waveform,
    *,
};
use hemo_geom::{
    Point3,
    centerline::{Branch, CenterlineGraph, CenterlineNode},
};
use hemo_solver_1d::coupling::VesselEnd;
use hemo_twin_state::assembly::*;
use std::collections::BTreeMap;

struct Model {
    graph: CenterlineGraph,
    knots: Vec<f64>,
    restrictions: BTreeMap<u32, FlowRestriction>,
}
fn wall(e: f64) -> ElasticWall {
    ElasticWall::new(
        Pressure::new::<pascal>(e),
        Length::new::<meter>(0.0002),
        0.5,
    )
    .unwrap()
}
impl NetworkAnatomy for Model {
    fn centerlines(&self) -> &CenterlineGraph {
        &self.graph
    }
    fn wall_at(&self, _: u32, s: f64) -> Result<ElasticWall> {
        Ok(wall(
            if self.knots.len() == 2 && s > self.knots[0] && s < self.knots[1] {
                1_200_000.0
            } else {
                300_000.0
            },
        ))
    }
    fn material_boundaries(&self, _: u32) -> Result<Vec<f64>> {
        Ok(self.knots.clone())
    }
    fn restriction(&self, b: u32) -> Result<FlowRestriction> {
        Ok(self
            .restrictions
            .get(&b)
            .copied()
            .unwrap_or(FlowRestriction::ResistanceMultiplier(1.0)))
    }
}
fn port(branch_id: u32, end: VesselEnd) -> BranchPort {
    BranchPort { branch_id, end }
}
fn bifurcation(reorder: bool) -> Model {
    let nodes = [
        (0.0, 0.0, 0.0013),
        (0.02, 0.0, 0.001),
        (0.04, 0.01, 0.001),
        (0.04, -0.01, 0.001),
    ]
    .into_iter()
    .map(|(x, y, r)| CenterlineNode {
        position_m: Point3::new(x, y, 0.0),
        radius_m: r,
    })
    .collect();
    // One daughter is deliberately reversed to exercise terminal port signs.
    let mut branches = vec![
        Branch {
            id: 40,
            nodes: vec![0, 1],
        },
        Branch {
            id: 10,
            nodes: vec![1, 2],
        },
        Branch {
            id: 90,
            nodes: vec![3, 1],
        },
    ];
    if reorder {
        branches.reverse();
    }
    Model {
        graph: CenterlineGraph::new(nodes, branches).unwrap(),
        knots: vec![],
        restrictions: BTreeMap::new(),
    }
}
fn terminal_rcr() -> TerminalCondition {
    TerminalCondition::Rcr {
        parameters: WindkesselRcr {
            proximal: Resistance::from_si(1e9).unwrap(),
            distal: Resistance::from_si(4e9).unwrap(),
            compliance: Compliance::from_si(2e-10).unwrap(),
            venous_pressure: Pressure::new::<pascal>(10_000.0),
        },
        initial_capacitor_pressure: Pressure::new::<pascal>(10_000.0),
    }
}
fn config(pulse: bool) -> NetworkConfiguration {
    NetworkConfiguration {
        boundaries: BoundaryConditions::new(vec![
            (
                port(40, VesselEnd::Start),
                TerminalCondition::Flow(
                    Waveform::new(
                        vec![0.0, 0.005, 0.01, 0.02],
                        vec![0.0, if pulse { 1e-7 } else { 0.0 }, 0.0, 0.0],
                        false,
                    )
                    .unwrap(),
                ),
            ),
            (port(10, VesselEnd::End), terminal_rcr()),
            (port(90, VesselEnd::Start), terminal_rcr()),
        ])
        .unwrap(),
        assembly: AssemblyOptions::default(),
    }
}
#[test]
fn branched_assembly_is_deterministic_and_preserves_physical_lengths() {
    let first = bifurcation(false);
    let a = assemble(&first, &config(false)).unwrap();
    let b = assemble(&bifurcation(true), &config(false)).unwrap();
    let keys = |n: &AssembledNetwork| {
        n.locations()
            .iter()
            .map(|x| (x.segment_id, x.branch_id, x.start_s, x.end_s))
            .collect::<Vec<_>>()
    };
    assert_eq!(keys(&a), keys(&b));
    assert_eq!(a.terminal_nodes(), b.terminal_nodes());
    assert_eq!(a.branch_count(), 3);
    for branch in first.graph.branches() {
        let pieces = a
            .locations()
            .iter()
            .filter(|p| p.branch_id == branch.id)
            .collect::<Vec<_>>();
        assert_eq!(pieces[0].start_s, 0.0);
        assert_eq!(pieces.last().unwrap().end_s, 1.0);
        assert!(pieces.windows(2).all(|p| p[0].end_s == p[1].start_s));
        let length: f64 = pieces
            .iter()
            .map(|p| {
                a.network()
                    .segment(p.segment_id)
                    .unwrap()
                    .vessel()
                    .tube()
                    .length()
                    .value
            })
            .sum();
        assert!((length - first.graph.branch_length_m(branch.id).unwrap()).abs() < 1e-14);
    }
    let frame = a.frame().unwrap();
    assert!(
        frame
            .branches
            .iter()
            .all(|b| (b.inlet_pressure.value - 10_000.0).abs() < 1e-6
                && b.inlet_flow.value.abs() < 1e-16)
    );
}
#[test]
fn actual_branched_pulse_reaches_both_oriented_rcr_outlets_and_conserves_storage() {
    let mut network = assemble(&bifurcation(false), &config(true)).unwrap();
    let initial = network.network().stored_volume().value;
    let report = network.advance(Time::new::<second>(0.008)).unwrap();
    let frame = network.frame().unwrap();
    let forward = frame.branches.iter().find(|b| b.branch_id == 10).unwrap();
    let reversed = frame.branches.iter().find(|b| b.branch_id == 90).unwrap();
    assert!(forward.outlet_flow.value > 0.0);
    assert!(reversed.inlet_flow.value < 0.0);
    assert!(forward.outlet_pressure.value > 10_000.0 && reversed.inlet_pressure.value > 10_000.0);
    assert!(report.volume_balance_error.value.abs() < 1e-17);
    assert!(
        (network.network().stored_volume().value - initial - report.external_volume_in.value
            + report.distal_volume_out.value)
            .abs()
            < 1e-17
    );
}
#[test]
fn material_interfaces_are_exact_and_closure_is_applied_only_once_per_branch() {
    let mut anatomy = bifurcation(false);
    anatomy.knots = vec![0.33333333333331, 0.72];
    anatomy.restrictions.insert(10, FlowRestriction::Closed);
    anatomy
        .restrictions
        .insert(40, FlowRestriction::ResistanceMultiplier(4.0));
    let network = assemble(&anatomy, &config(false)).unwrap();
    for branch in [10, 40, 90] {
        for &s in &anatomy.knots {
            assert!(
                network
                    .locations()
                    .iter()
                    .any(|p| p.branch_id == branch && p.end_s == s)
            );
        }
        let closed = network
            .locations()
            .iter()
            .filter(|p| {
                p.branch_id == branch
                    && matches!(
                        network
                            .network()
                            .segment(p.segment_id)
                            .unwrap()
                            .restriction(),
                        FlowRestriction::Closed
                    )
            })
            .collect::<Vec<_>>();
        if branch == 10 {
            assert_eq!(closed.len(), 1);
            assert_eq!(closed[0].end_s, 1.0);
        } else {
            assert!(closed.is_empty());
        }
    }
    for location in network.locations() {
        let vessel = network
            .network()
            .segment(location.segment_id)
            .unwrap()
            .vessel();
        let midpoint = 0.5 * (location.start_s + location.end_s);
        let radius = anatomy
            .graph
            .sample(location.branch_id, midpoint)
            .unwrap()
            .radius_m;
        let k = anatomy
            .wall_at(location.branch_id, midpoint)
            .unwrap()
            .tube_stiffness(Length::new::<meter>(radius))
            .unwrap()
            .value;
        assert!(
            (vessel
                .tube()
                .wave_speed_m_s(vessel.tube().reference_area())
                .unwrap()
                .powi(2)
                - k / (2.0 * 1060.0))
                .abs()
                < 1e-10
        );
        if location.branch_id == 40 {
            assert_eq!(
                network
                    .network()
                    .segment(location.segment_id)
                    .unwrap()
                    .restriction(),
                FlowRestriction::ResistanceMultiplier(4.0)
            );
        }
    }
}
#[test]
fn incomplete_boundaries_bad_materials_and_oversized_discretization_are_rejected() {
    let anatomy = bifurcation(false);
    let mut c = config(false);
    c.boundaries = BoundaryConditions::new(vec![]).unwrap();
    assert!(assemble(&anatomy, &c).is_err());
    let mut entries = config(false)
        .boundaries
        .entries()
        .iter()
        .map(|(p, c)| (*p, c.clone()))
        .collect::<Vec<_>>();
    entries.push((port(40, VesselEnd::End), TerminalCondition::Closed));
    c.boundaries = BoundaryConditions::new(entries).unwrap();
    assert!(assemble(&anatomy, &c).is_err());
    assert!(
        BoundaryConditions::new(vec![
            (port(40, VesselEnd::Start), TerminalCondition::Closed);
            2
        ])
        .is_err()
    );
    c = config(false);
    c.assembly.network.maximum_cells = 8;
    assert!(matches!(
        assemble(&anatomy, &c),
        Err(Error::ResourceLimit(_))
    ));
    c = config(false);
    c.assembly.target_cell_length = Length::new::<meter>(1e-20);
    assert!(matches!(
        assemble(&anatomy, &c),
        Err(Error::ResourceLimit(_))
    ));
    c = config(false);
    c.assembly.maximum_segments = 2;
    assert!(matches!(
        assemble(&anatomy, &c),
        Err(Error::ResourceLimit(_))
    ));
    for knots in [vec![f64::NAN], vec![0.5, 0.5 + 1e-12], vec![-0.1]] {
        let mut bad = bifurcation(false);
        bad.knots = knots;
        assert!(assemble(&bad, &config(false)).is_err());
    }
}
#[test]
fn centerline_cycle_assembles_without_forcing_tree_topology() {
    let model = Model {
        graph: CenterlineGraph::new(
            vec![
                CenterlineNode {
                    position_m: Point3::new(0.0, 0.0, 0.0),
                    radius_m: 0.001,
                },
                CenterlineNode {
                    position_m: Point3::new(0.01, 0.0, 0.0),
                    radius_m: 0.001,
                },
                CenterlineNode {
                    position_m: Point3::new(0.005, 0.01, 0.0),
                    radius_m: 0.001,
                },
            ],
            vec![
                Branch {
                    id: 1,
                    nodes: vec![0, 1],
                },
                Branch {
                    id: 2,
                    nodes: vec![1, 2],
                },
                Branch {
                    id: 3,
                    nodes: vec![2, 0],
                },
            ],
        )
        .unwrap(),
        knots: vec![],
        restrictions: BTreeMap::new(),
    };
    let mut network = assemble(
        &model,
        &NetworkConfiguration {
            boundaries: BoundaryConditions::new(vec![]).unwrap(),
            assembly: AssemblyOptions::default(),
        },
    )
    .unwrap();
    assert!(network.terminal_nodes().is_empty());
    let report = network.advance(Time::new::<second>(0.002)).unwrap();
    assert!(report.volume_balance_error.value.abs() < 1e-18);
}
