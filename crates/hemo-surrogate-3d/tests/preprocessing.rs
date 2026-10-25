use hemo_core::Error;
use hemo_surrogate_3d::{
    contract::GraphRecord,
    preprocess::{
        BoundaryVertices, PreprocessingLimits, PreprocessingOptions, VOLUME_SCHEMA, VolumeRecord,
        preprocess,
    },
};
use serde::Deserialize;
use std::cell::Cell;

#[derive(Deserialize)]
struct Fixture {
    volume: VolumeRecord,
    graph: GraphRecord,
    sample_indices: [Vec<u32>; 2],
}
fn fixture() -> Fixture {
    serde_json::from_str(include_str!("fixtures/preprocessing-grid.json")).unwrap()
}

#[test]
fn entire_native_hierarchy_matches_frozen_python_operator_fixture_exactly() {
    let fixture = fixture();
    let result = preprocess(
        fixture.volume.clone(),
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(
        serde_json::to_value(result.graph).unwrap(),
        serde_json::to_value(fixture.graph).unwrap()
    );
    assert_eq!(result.sample_indices, fixture.sample_indices);
    assert_eq!(result.diagnostics.input_nodes, 343);
    assert_eq!(result.diagnostics.tetrahedra, 1296);
    assert_eq!(result.diagnostics.boundary_faces, 432);
    assert_eq!(result.diagnostics.boundary_vertices, 218);
    assert_eq!(
        result.diagnostics.fps_distance_evaluations,
        343 * 14 + 14 * 2
    );
}

#[test]
fn explicit_starts_are_repeatable_and_preserve_original_volume_correspondence() {
    let volume = fixture().volume;
    let options = PreprocessingOptions {
        first_samples: [31, 5],
    };
    let a = preprocess(volume.clone(), options, Default::default(), || false).unwrap();
    let b = preprocess(volume.clone(), options, Default::default(), || false).unwrap();
    assert_eq!(a.graph.scales[0].positions, volume.positions);
    assert_eq!(a.graph.features.len(), volume.positions.len());
    assert!(a.sample_indices[0].contains(&31));
    assert!(a.sample_indices[1].contains(&5));
    assert_eq!(
        serde_json::to_value(a.graph).unwrap(),
        serde_json::to_value(b.graph).unwrap()
    );
    for i in 0..2 {
        assert_eq!(a.sample_indices[i], b.sample_indices[i]);
    }
}

#[test]
fn cell_order_is_preserved_for_the_released_four_cycle_graph() {
    let mut volume = fixture().volume;
    for cell in &mut volume.tetrahedra {
        cell.swap(0, 1);
    }
    let mut expected = std::collections::BTreeSet::new();
    for t in &volume.tetrahedra {
        for [a, b] in [[t[0], t[1]], [t[1], t[2]], [t[2], t[3]], [t[0], t[3]]] {
            expected.insert([a, b]);
            expected.insert([b, a]);
        }
    }
    let result = preprocess(volume, Default::default(), Default::default(), || false).unwrap();
    assert_eq!(
        result.graph.scales[0].edges,
        expected.into_iter().collect::<Vec<_>>()
    );
}

#[test]
fn volume_admission_rejects_malformed_coordinates_cells_and_labels() {
    let base = fixture().volume;
    let mut bad = base.clone();
    bad.schema = "unknown".into();
    assert!(matches!(
        preprocess(bad, Default::default(), Default::default(), || false),
        Err(Error::Unsupported(_))
    ));
    let mut cases = Vec::new();
    let mut bad = base.clone();
    bad.positions[0][0] = f32::NAN;
    cases.push(bad);
    let mut bad = base.clone();
    bad.positions[0] = bad.positions[1];
    cases.push(bad);
    let mut bad = base.clone();
    bad.positions[0][0] = f32::MAX;
    cases.push(bad);
    let mut bad = base.clone();
    bad.tetrahedra[0][0] = 343;
    cases.push(bad);
    let mut bad = base.clone();
    bad.tetrahedra[0][0] = bad.tetrahedra[0][1];
    cases.push(bad);
    let mut bad = base.clone();
    bad.tetrahedra.push(bad.tetrahedra[0]);
    cases.push(bad);
    let mut bad = base.clone();
    bad.positions.push([0.2, 0.2, 0.2]);
    cases.push(bad);
    let mut bad = base.clone();
    bad.boundaries.inlet.clear();
    cases.push(bad);
    let mut bad = base.clone();
    bad.boundaries.inlet.push(bad.boundaries.inlet[0]);
    cases.push(bad);
    let mut bad = base.clone();
    bad.boundaries.inlet[0] = 171;
    cases.push(bad); // interior
    let mut bad = base;
    bad.boundaries.inlet.pop();
    cases.push(bad);
    for bad in cases {
        assert!(matches!(
            preprocess(bad, Default::default(), Default::default(), || false),
            Err(Error::InvalidInput(_))
        ));
    }
    let small = small_complex(
        vec![[0., 0., 0.], [0.1, 0., 0.], [0., 0.1, 0.], [0., 0., 0.1]],
        vec![[0, 1, 2, 3]],
    );
    assert!(matches!(
        preprocess(small, Default::default(), Default::default(), || false),
        Err(Error::InvalidInput("SEGNN sampling size or initial vertex"))
    ));
    let mut isolated = fixture().volume;
    for point in &mut isolated.positions {
        for coordinate in point {
            *coordinate *= 100.;
        }
    }
    assert!(matches!(
        preprocess(isolated, Default::default(), Default::default(), || false),
        Err(Error::InvalidInput("SEGNN isolated radius vertex"))
    ));
}

fn small_complex(positions: Vec<[f32; 3]>, tetrahedra: Vec<[u32; 4]>) -> VolumeRecord {
    let n = positions.len();
    VolumeRecord {
        schema: VOLUME_SCHEMA.into(),
        units: hemo_surrogate_3d::contract::SourceUnits::UnspecifiedSourceUnits,
        positions,
        tetrahedra,
        boundaries: BoundaryVertices {
            inlet: vec![0],
            wall: (1..n as u32 - 1).collect(),
            outlets: vec![n as u32 - 1],
        },
    }
}

#[test]
fn topology_checks_reject_same_side_neighbors_nonmanifold_faces_and_disconnection() {
    let same_side = small_complex(
        vec![
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [0.1, 0.1, 0.5],
        ],
        vec![[0, 1, 2, 3], [0, 1, 2, 4]],
    );
    assert!(matches!(
        preprocess(same_side, Default::default(), Default::default(), || false),
        Err(Error::InvalidInput(
            "SEGNN duplicate or same-side tetrahedra"
        ))
    ));
    let nonmanifold = small_complex(
        vec![
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [0., 0., -1.],
            [0.1, 0.1, 0.5],
        ],
        vec![[0, 1, 2, 3], [0, 1, 2, 4], [0, 1, 2, 5]],
    );
    assert!(matches!(
        preprocess(nonmanifold, Default::default(), Default::default(), || {
            false
        }),
        Err(Error::InvalidInput("SEGNN nonmanifold tetrahedron face"))
    ));
    let mut volume = fixture().volume;
    let original = volume.clone();
    let offset = volume.positions.len() as u32;
    volume
        .positions
        .extend(original.positions.iter().map(|p| [p[0] + 1., p[1], p[2]]));
    volume
        .tetrahedra
        .extend(original.tetrahedra.iter().map(|t| t.map(|i| i + offset)));
    assert!(matches!(
        preprocess(volume, Default::default(), Default::default(), || false),
        Err(Error::InvalidInput(
            "SEGNN disconnected tetrahedron complex"
        ))
    ));
    let flat = small_complex(
        vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0.5, 0.5, 0.]],
        vec![[0, 1, 2, 3]],
    );
    assert!(matches!(
        preprocess(flat, Default::default(), Default::default(), || false),
        Err(Error::InvalidInput("SEGNN degenerate tetrahedron"))
    ));
}

#[test]
fn work_and_allocation_limits_fail_without_a_partial_graph() {
    let volume = fixture().volume;
    for limits in [
        PreprocessingLimits {
            maximum_nodes: 342,
            ..Default::default()
        },
        PreprocessingLimits {
            maximum_tetrahedra: 1295,
            ..Default::default()
        },
        PreprocessingLimits {
            maximum_face_records: 5183,
            ..Default::default()
        },
        PreprocessingLimits {
            maximum_edge_candidates: 10367,
            ..Default::default()
        },
        PreprocessingLimits {
            maximum_fps_distances: 1,
            ..Default::default()
        },
        PreprocessingLimits {
            maximum_spatial_work: 1,
            ..Default::default()
        },
        PreprocessingLimits {
            graph: hemo_surrogate_3d::PreparationLimits {
                maximum_reduction_indices: 1,
                ..Default::default()
            },
            ..Default::default()
        },
    ] {
        assert!(matches!(
            preprocess(volume.clone(), Default::default(), limits, || false),
            Err(Error::ResourceLimit(_))
        ));
    }
    assert!(matches!(
        preprocess(
            volume.clone(),
            PreprocessingOptions {
                first_samples: [343, 0]
            },
            Default::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        preprocess(
            volume.clone(),
            Default::default(),
            Default::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
    let visits = Cell::new(0);
    assert!(matches!(
        preprocess(volume, Default::default(), Default::default(), || {
            visits.set(visits.get() + 1);
            visits.get() > 100
        }),
        Err(Error::Cancelled)
    ));
}

#[test]
fn volume_json_rejects_unknown_fields_and_unit_claims() {
    let volume = fixture().volume;
    let mut value = serde_json::to_value(&volume).unwrap();
    value["patient_name"] = serde_json::json!("excluded");
    assert!(serde_json::from_value::<VolumeRecord>(value).is_err());
    let mut value = serde_json::to_value(volume).unwrap();
    value["units"] = serde_json::json!("metres");
    assert!(serde_json::from_value::<VolumeRecord>(value).is_err());
}
