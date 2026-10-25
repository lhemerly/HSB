mod common;
use hemo_core::uom::si::{length::meter, pressure::pascal};
use hemo_core::{Error, Length, Pressure, Result, wall::ElasticWall};
use hemo_geom::{
    HalfEdgeMesh, Point3, TriangleMesh, Vector3,
    centerline::{Branch, CenterlineGraph, CenterlineNode},
    extraction::*,
};
use hemo_intervene::{Capsule, CpuDeformer, ExpansionField, revision::*};

fn wall(modulus: f64) -> ElasticWall {
    ElasticWall::new(
        Pressure::new::<pascal>(modulus),
        Length::new::<meter>(0.0002),
        0.5,
    )
    .unwrap()
}
fn options() -> RevisionOptions {
    RevisionOptions {
        centerlines: CenterlineOptions {
            sample_spacing_m: 0.002,
            ..Default::default()
        },
        ..Default::default()
    }
}
fn baseline() -> AnatomyRevision {
    let (surface, _, _) = common::fixture(25, 16, 1, Vector3::zeros());
    let request = CenterlineRequest::from_inlet_boundary(&surface, 0).unwrap();
    AnatomyRevision::extract(surface, request, wall(300_000.0), options().centerlines).unwrap()
}
fn stent() -> Intervention {
    Intervention::Stent {
        interval: BranchInterval::new(0, 0.3, 0.7).unwrap(),
        target_radius: Length::new::<meter>(0.0018),
        blend: Length::new::<meter>(0.0),
        effective_wall: wall(1_200_000.0),
    }
}
fn balloon() -> Intervention {
    Intervention::Angioplasty {
        branch_id: 0,
        center_s: 0.5,
        balloon_length: Length::new::<meter>(0.016),
        nominal_radius: Length::new::<meter>(0.0018),
        blend: Length::new::<meter>(0.0),
        retained_fraction: 0.5,
    }
}

#[test]
fn stent_and_balloon_create_independent_revisions_with_real_centerline_refresh() {
    let root = baseline();
    let old_vertices = root.surface().mesh().vertices().to_vec();
    let engine = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, options()).unwrap();
    let stented = engine.apply_batch(&root, &[stent()]).unwrap();
    let ballooned = engine.apply_batch(&root, &[balloon()]).unwrap();
    for child in [&stented, &ballooned] {
        assert_eq!(child.parent_id(), Some(root.id()));
        assert_eq!(child.root_id(), root.id());
        assert_eq!(child.generation(), 1);
        assert_eq!(child.history().len(), 1);
        assert_eq!(
            child.centerlines().branches()[0].id,
            root.centerlines().branches()[0].id
        );
        assert!(
            child.history()[0]
                .centerline_refresh
                .as_ref()
                .unwrap()
                .extraction
                .delaunay_tetrahedra
                > 100
        );
        for ring in root.surface().boundary_loops() {
            for &i in ring {
                assert_eq!(
                    child.surface().mesh().vertices()[i as usize],
                    old_vertices[i as usize]
                );
            }
        }
    }
    assert_ne!(stented.id(), ballooned.id());
    assert_eq!(root.surface().mesh().vertices(), old_vertices);
    assert_eq!(root.history().len(), 0);
    assert!(root.wall_patches().is_empty());
    let before = root.section(0, 0.5).unwrap();
    let after = stented.section(0, 0.5).unwrap();
    let retained = ballooned.section(0, 0.5).unwrap();
    assert!(after.radius.value > before.radius.value * 1.6);
    assert!(
        (after.radius.value / (0.0018 * (std::f64::consts::PI / 16.0).cos()) - 1.0).abs() < 0.03
    );
    assert!(
        (retained.radius.value / (0.0014 * (std::f64::consts::PI / 16.0).cos()) - 1.0).abs() < 0.04
    );
    assert_eq!(after.wall, wall(1_200_000.0));
    assert_eq!(retained.wall, before.wall);
    assert_eq!(stented.section(0, 0.1).unwrap().wall, before.wall);
    let wave_speed = |section: SectionProperties| {
        use hemo_core::uom::si::{
            area::square_meter, dynamic_viscosity::pascal_second,
            mass_density::kilogram_per_cubic_meter,
        };
        use hemo_core::{Area, DynamicViscosity, MassDensity};
        let area = Area::new::<square_meter>(std::f64::consts::PI * section.radius.value.powi(2));
        hemo_solver_1d::Tube::from_wall(
            Length::new::<meter>(0.01),
            area,
            Pressure::new::<pascal>(10_000.0),
            section.wall,
            MassDensity::new::<kilogram_per_cubic_meter>(1060.0),
            DynamicViscosity::new::<pascal_second>(0.004),
        )
        .unwrap()
        .wave_speed_m_s(area)
        .unwrap()
    };
    assert!(wave_speed(after) > wave_speed(before) * 1.4);
    assert!(wave_speed(retained) < wave_speed(before));
    // A second geometry update remaps the existing stent anchors, while its
    // material assignment remains associated with the stable branch ID.
    let second = engine
        .apply_batch(
            &stented,
            &[Intervention::Angioplasty {
                branch_id: 0,
                center_s: 0.5,
                balloon_length: Length::new::<meter>(0.016),
                nominal_radius: Length::new::<meter>(0.002),
                blend: Length::new::<meter>(0.0),
                retained_fraction: 0.5,
            }],
        )
        .unwrap();
    assert_eq!(second.parent_id(), Some(stented.id()));
    assert_eq!(second.root_id(), root.id());
    assert_eq!(second.generation(), 2);
    assert_eq!(second.section(0, 0.5).unwrap().wall, after.wall);
    assert_eq!(second.wall_patches().len(), 1);
    let patch = second.wall_patches()[0].interval();
    assert!(
        (second
            .centerlines()
            .sample(0, patch.start_s())
            .unwrap()
            .position_m
            - root.centerlines().sample(0, 0.3).unwrap().position_m)
            .norm()
            < 1e-5
    );
}

struct FailedRefresh;
impl CenterlineExtractor for FailedRefresh {
    fn extract(
        &self,
        _: &HalfEdgeMesh,
        _: &CenterlineRequest,
        _: CenterlineOptions,
    ) -> Result<CenterlineExtraction> {
        Err(Error::Numerical("injected refresh failure"))
    }
}
#[test]
fn batch_and_refresh_failures_leave_all_baseline_state_unchanged() {
    let root = baseline();
    let original = root.surface().mesh().vertices().to_vec();
    let id = root.id();
    let engine = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, options()).unwrap();
    assert!(
        engine
            .apply_batch(
                &root,
                &[
                    stent(),
                    Intervention::Occlude {
                        branch_id: 999,
                        restriction: FlowRestriction::Closed
                    }
                ]
            )
            .is_err()
    );
    let failing = InterventionEngine::new(&CpuDeformer, &FailedRefresh, options()).unwrap();
    assert!(matches!(
        failing.apply_batch(&root, &[stent()]),
        Err(Error::Numerical("injected refresh failure"))
    ));
    assert_eq!(root.id(), id);
    assert_eq!(root.surface().mesh().vertices(), original);
    assert_eq!(root.section(0, 0.5).unwrap().wall, wall(300_000.0));
    assert!(root.history().is_empty() && root.wall_patches().is_empty());
    let limited = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions {
            maximum_history: 1,
            ..options()
        },
    )
    .unwrap();
    assert!(matches!(
        limited.apply_batch(&root, &[stent(), balloon()]),
        Err(Error::ResourceLimit(_))
    ));
    engine.apply_batch(&root, &[stent()]).unwrap();
}

#[test]
fn resistance_changes_are_typed_composable_and_do_not_reuse_infinite_values() {
    let root = baseline();
    let engine = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, options()).unwrap();
    let scaled = engine
        .apply_batch(
            &root,
            &[
                Intervention::Occlude {
                    branch_id: 0,
                    restriction: FlowRestriction::ResistanceMultiplier(3.0),
                },
                Intervention::Occlude {
                    branch_id: 0,
                    restriction: FlowRestriction::ResistanceMultiplier(5.0),
                },
            ],
        )
        .unwrap();
    assert_eq!(
        scaled.section(0, 0.5).unwrap().restriction,
        FlowRestriction::ResistanceMultiplier(15.0)
    );
    assert_eq!(
        scaled.surface().mesh().vertices(),
        root.surface().mesh().vertices()
    );
    assert!(
        scaled
            .history()
            .iter()
            .all(|h| h.deformation.is_none() && h.centerline_refresh.is_none())
    );
    let closed = engine
        .apply_batch(
            &scaled,
            &[Intervention::Occlude {
                branch_id: 0,
                restriction: FlowRestriction::Closed,
            }],
        )
        .unwrap();
    assert_eq!(
        closed.section(0, 0.5).unwrap().restriction,
        FlowRestriction::Closed
    );
    assert!(
        engine
            .apply_batch(
                &closed,
                &[Intervention::Occlude {
                    branch_id: 0,
                    restriction: FlowRestriction::ResistanceMultiplier(2.0)
                }]
            )
            .is_err()
    );
    assert!(
        engine
            .apply_batch(
                &root,
                &[Intervention::Occlude {
                    branch_id: 0,
                    restriction: FlowRestriction::ResistanceMultiplier(f64::INFINITY)
                }]
            )
            .is_err()
    );
    assert!(engine.apply_batch(&root, &[]).is_err());
}

#[test]
fn wall_serialization_is_explicit_si_and_revalidates_inputs() {
    let value = serde_json::to_value(wall(300_000.0)).unwrap();
    assert_eq!(value["young_modulus_pa"], 300_000.0);
    assert_eq!(value["thickness_m"], 0.0002);
    assert_eq!(
        serde_json::from_value::<ElasticWall>(value.clone()).unwrap(),
        wall(300_000.0)
    );
    let mut invalid = value;
    invalid["poisson_ratio"] = serde_json::json!(0.8);
    assert!(serde_json::from_value::<ElasticWall>(invalid).is_err());
}

#[test]
fn branch_influence_protects_other_vessels_and_all_open_ports() {
    let (left, _, _) = common::fixture(9, 16, 1, Vector3::zeros());
    let (right, _, _) = common::fixture(9, 16, 1, Vector3::new(0.004, 0.0, 0.0));
    let count = left.mesh().vertices().len();
    let vertices = left
        .mesh()
        .vertices()
        .iter()
        .chain(right.mesh().vertices())
        .copied()
        .collect();
    let triangles = left
        .mesh()
        .triangles()
        .iter()
        .copied()
        .chain(
            right
                .mesh()
                .triangles()
                .iter()
                .map(|t| t.map(|i| i + count as u32)),
        )
        .collect();
    let surface = HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles).unwrap()).unwrap();
    let graph = CenterlineGraph::new(
        vec![
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.0),
                radius_m: 0.001,
            },
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.04),
                radius_m: 0.001,
            },
            CenterlineNode {
                position_m: Point3::new(0.004, 0.0, 0.0),
                radius_m: 0.001,
            },
            CenterlineNode {
                position_m: Point3::new(0.004, 0.0, 0.04),
                radius_m: 0.001,
            },
        ],
        vec![
            Branch {
                id: 0,
                nodes: vec![0, 1],
            },
            Branch {
                id: 1,
                nodes: vec![2, 3],
            },
        ],
    )
    .unwrap();
    // Deliberately overlaps both vessels; only named-branch ownership protects
    // the neighboring vessel from this oversized field.
    let field = ExpansionField::new(
        vec![Capsule::new(Point3::origin(), Point3::new(0.0, 0.0, 0.04), 0.006).unwrap()],
        0.0,
    )
    .unwrap();
    let weights = branch_influence(
        &surface,
        &graph,
        &field,
        BranchInterval::new(0, 0.25, 0.75).unwrap(),
        Length::new::<meter>(0.005),
        Length::new::<meter>(1e-9),
        2_000_000_000,
    )
    .unwrap();
    assert!(weights.values()[..count].contains(&1.0));
    assert!(weights.values()[count..].iter().all(|w| *w == 0.0));
    for ring in surface.boundary_loops() {
        for &i in ring {
            assert_eq!(weights.values()[i as usize], 0.0);
        }
    }
    for (p, &w) in surface.mesh().vertices()[..count]
        .iter()
        .zip(weights.values())
    {
        if p.z <= 0.01 || p.z >= 0.03 {
            assert_eq!(w, 0.0);
        }
    }
}

#[test]
fn segmented_y_intervention_preserves_terminal_branch_identities() {
    use hemo_geom::segmentation::*;
    let n = 25;
    let geometry = GridGeometry::new(
        [n; 3],
        Point3::new(-0.0108, -0.0108, -0.0108),
        [Vector3::x(), Vector3::y(), Vector3::z()].map(|v| v * 0.0009),
    )
    .unwrap();
    let ends = [
        Point3::new(0.0, 0.0, -0.007),
        Point3::new(-0.004, 0.0, 0.006),
        Point3::new(0.004, 0.0, 0.006),
    ];
    let mut values = Vec::new();
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let p = geometry.voxel_position([x, y, z]).unwrap();
                values.push(
                    ends.iter()
                        .map(|end| {
                            let t = (p.coords.dot(&end.coords) / end.coords.norm_squared())
                                .clamp(0.0, 1.0);
                            0.0018 - (p.coords - end.coords * t).norm()
                        })
                        .fold(f64::NEG_INFINITY, f64::max) as f32,
                );
            }
        }
    }
    let surface = MarchingTetrahedra
        .extract(
            ScalarGrid::new(geometry, &values).unwrap(),
            IsoOptions {
                level: 0.0,
                outside_padding: None,
                ..Default::default()
            },
        )
        .unwrap();
    let request = CenterlineRequest {
        source: TerminalSeed::Interior(ends[0]),
        targets: ends[1..]
            .iter()
            .copied()
            .map(TerminalSeed::Interior)
            .collect(),
    };
    let root =
        AnatomyRevision::extract(surface, request, wall(300_000.0), options().centerlines).unwrap();
    assert_eq!(root.centerlines().branches().len(), 3);
    let target = root
        .centerlines()
        .branches()
        .iter()
        .find(|b| {
            (root.centerlines().nodes()[*b.nodes.last().unwrap()].position_m - ends[1]).norm()
                < 1e-10
        })
        .unwrap()
        .id;
    let old = hemo_geom::centerline_index::CenterlineIndex::new(root.centerlines());
    let radius = root.section(target, 0.55).unwrap().radius.value * 1.15;
    let engine = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions {
            feather_length: Length::new::<meter>(0.0004),
            ..options()
        },
    )
    .unwrap();
    let revised = engine
        .apply_batch(
            &root,
            &[Intervention::Stent {
                interval: BranchInterval::new(target, 0.35, 0.75).unwrap(),
                target_radius: Length::new::<meter>(radius),
                blend: Length::new::<meter>(0.0003),
                effective_wall: wall(1_200_000.0),
            }],
        )
        .unwrap();
    assert!(
        revised.history()[0]
            .deformation
            .as_ref()
            .unwrap()
            .moved_vertices
            > 0
    );
    assert_eq!(revised.centerlines().branches().len(), 3);
    for branch in root.centerlines().branches() {
        let end = root.centerlines().nodes()[*branch.nodes.last().unwrap()].position_m;
        if ends[1..].iter().any(|p| (*p - end).norm() < 1e-10) {
            let after = revised
                .centerlines()
                .branches()
                .iter()
                .find(|b| b.id == branch.id)
                .unwrap();
            assert!(
                (revised.centerlines().nodes()[*after.nodes.last().unwrap()].position_m - end)
                    .norm()
                    < 1e-10
            );
        }
    }
    for (a, b) in root
        .surface()
        .mesh()
        .vertices()
        .iter()
        .zip(revised.surface().mesh().vertices())
    {
        if old.nearest_branches(*a).unwrap().0.branch_id != target {
            assert_eq!(a, b);
        }
    }
    assert_eq!(
        revised.section(target, 0.55).unwrap().wall,
        wall(1_200_000.0)
    );
}
