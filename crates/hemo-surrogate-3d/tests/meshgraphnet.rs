use hemo_core::{Error, Result};
use hemo_surrogate_3d::{
    CpuBackend,
    meshgraphnet::{
        GraphLimits, InferenceLimits, MeshGraphNet, PreparedGraph, Stage, TraceSink,
        contract::{GraphRecord, Matrix, ModelLimits, ModelRecord},
    },
};
use serde::Deserialize;
use std::cell::Cell;

type Mutation<T> = Box<dyn Fn(&mut T)>;

#[derive(Deserialize)]
struct Fixture {
    model: ModelRecord,
    graph: GraphRecord,
    trace: Vec<Reference>,
}
#[derive(Deserialize)]
struct Reference {
    stage: Stage,
    values: Matrix,
}
fn fixture() -> Fixture {
    serde_json::from_str(include_str!("fixtures/meshgraphnet.json")).unwrap()
}
fn prepare(record: GraphRecord) -> PreparedGraph {
    PreparedGraph::new(record, GraphLimits::default(), || false).unwrap()
}
fn model(record: ModelRecord) -> MeshGraphNet<CpuBackend> {
    MeshGraphNet::new(record, ModelLimits::default(), Default::default()).unwrap()
}
fn near(actual: &Matrix, expected: &Matrix) {
    assert_eq!(
        (actual.rows, actual.columns),
        (expected.rows, expected.columns)
    );
    assert_eq!(actual.values.len(), expected.values.len());
    for (i, (a, b)) in actual.values.iter().zip(&expected.values).enumerate() {
        assert!(
            a.is_finite() && (a - b).abs() <= 3e-5 + 2e-5 * b.abs(),
            "element {i}: {a} vs {b}"
        );
    }
}
struct Trace(Vec<Reference>);
impl TraceSink for Trace {
    fn record(&mut self, stage: Stage, values: &Matrix) -> Result<()> {
        self.0.push(Reference {
            stage,
            values: values.clone(),
        });
        Ok(())
    }
}

#[test]
fn every_stage_matches_independent_pytorch_on_a_3d_multigraph() {
    let f = fixture();
    let graph = prepare(f.graph);
    let net = model(f.model);
    let mut trace = Trace(Vec::new());
    let result = net
        .predict(
            &graph,
            InferenceLimits::default(),
            || false,
            Some(&mut trace),
        )
        .unwrap();
    assert!(std::ptr::eq(result.graph(), &graph));
    assert_eq!(graph.node_count(), 28);
    assert_eq!(graph.edge_set_count(), 2);
    assert_eq!(trace.0.len(), f.trace.len());
    for (actual, expected) in trace.0.iter().zip(&f.trace) {
        assert_eq!(actual.stage, expected.stage);
        near(&actual.values, &expected.values);
    }
    near(result.normalized_output(), &f.trace.last().unwrap().values);
}

#[test]
fn batching_preserves_values_including_isolated_node() {
    let f = fixture();
    let graph = prepare(f.graph);
    let net = model(f.model);
    for maximum_batch_rows in [1, 7, 28, 65_535] {
        let result = net
            .predict(
                &graph,
                InferenceLimits {
                    maximum_batch_rows,
                    ..Default::default()
                },
                || false,
                None,
            )
            .unwrap();
        near(result.normalized_output(), &f.trace.last().unwrap().values);
    }
}

#[test]
fn node_and_edge_permutations_preserve_equivariance() {
    let mut f = fixture();
    let n = f.graph.nodes.rows;
    let c = f.graph.nodes.columns;
    let values = f.graph.nodes.values.clone();
    for i in 0..n {
        f.graph.nodes.values[i * c..(i + 1) * c]
            .copy_from_slice(&values[(n - 1 - i) * c..(n - i) * c]);
    }
    for set in &mut f.graph.edge_sets {
        for edge in &mut set.edges {
            *edge = [
                (n - 1 - edge[0] as usize) as u32,
                (n - 1 - edge[1] as usize) as u32,
            ];
        }
        set.edges.reverse();
        let c = set.features.columns;
        set.features.values = set
            .features
            .values
            .chunks_exact(c)
            .rev()
            .flatten()
            .copied()
            .collect();
    }
    let net = model(f.model);
    let graph = prepare(f.graph);
    let result = net
        .predict(&graph, InferenceLimits::default(), || false, None)
        .unwrap();
    let mut expected = f.trace.pop().unwrap().values;
    expected.values = expected
        .values
        .chunks_exact(expected.columns)
        .rev()
        .flatten()
        .copied()
        .collect();
    near(result.normalized_output(), &expected);
}

#[test]
fn model_admission_rejects_invalid_structure_and_nonfinite_parameters() {
    let base = fixture().model;
    let invalid: Vec<Mutation<ModelRecord>> = vec![
        Box::new(|m| m.schema.push('x')),
        Box::new(|m| m.latent_width = 0),
        Box::new(|m| m.edge_names[1] = m.edge_names[0].clone()),
        Box::new(|m| m.edge_names[0] = "bad/name".into()),
        Box::new(|m| m.edge_encoders.pop().map(|_| ()).unwrap()),
        Box::new(|m| m.processors.clear()),
        Box::new(|m| m.processors[0].edges.clear()),
        Box::new(|m| m.node_encoder.layers[0].weight.rows = usize::MAX),
        Box::new(|m| m.node_encoder.layers[0].bias[0] = f32::NAN),
        Box::new(|m| m.node_encoder.layers[0].weight.values[0] = f32::INFINITY),
        Box::new(|m| m.node_encoder.normalization.as_mut().unwrap().epsilon = 0.),
        Box::new(|m| {
            m.node_encoder
                .normalization
                .as_mut()
                .unwrap()
                .weight
                .pop()
                .map(|_| ())
                .unwrap()
        }),
        Box::new(|m| m.decoder.normalization = m.node_encoder.normalization.clone()),
    ];
    for mutate in invalid {
        let mut record = base.clone();
        mutate(&mut record);
        assert!(
            MeshGraphNet::<CpuBackend>::new(record, ModelLimits::default(), Default::default())
                .is_err()
        );
    }
    for limits in [
        ModelLimits {
            maximum_parameters: 10,
            ..Default::default()
        },
        ModelLimits {
            maximum_latent_width: usize::MAX,
            ..Default::default()
        },
        ModelLimits {
            maximum_mlp_layers: 1,
            ..Default::default()
        },
    ] {
        assert!(MeshGraphNet::<CpuBackend>::new(base.clone(), limits, Default::default()).is_err());
    }
}

#[test]
fn graph_admission_rejects_bad_indices_shapes_names_and_resource_limits() {
    let base = fixture().graph;
    let invalid: Vec<Mutation<GraphRecord>> = vec![
        Box::new(|g| g.schema.clear()),
        Box::new(|g| g.nodes.rows = usize::MAX),
        Box::new(|g| g.nodes.values[0] = f32::NAN),
        Box::new(|g| g.edge_sets[0].edges[0][1] = u32::MAX),
        Box::new(|g| g.edge_sets[0].features.values.clear()),
        Box::new(|g| g.edge_sets[1].name = g.edge_sets[0].name.clone()),
        Box::new(|g| g.edge_sets.clear()),
    ];
    for mutate in invalid {
        let mut record = base.clone();
        mutate(&mut record);
        assert!(PreparedGraph::new(record, GraphLimits::default(), || false).is_err());
    }
    for limits in [
        GraphLimits {
            maximum_nodes: 27,
            ..Default::default()
        },
        GraphLimits {
            maximum_edges: 1,
            ..Default::default()
        },
        GraphLimits {
            maximum_feature_elements: 1,
            ..Default::default()
        },
        GraphLimits {
            maximum_degree: 1,
            ..Default::default()
        },
        GraphLimits {
            maximum_reduction_indices: 1,
            ..Default::default()
        },
    ] {
        assert!(PreparedGraph::new(base.clone(), limits, || false).is_err());
    }
    assert!(matches!(
        PreparedGraph::new(base, GraphLimits::default(), || true),
        Err(Error::Cancelled)
    ));
}

#[test]
fn inference_rejects_mismatched_model_and_excessive_work_before_execution() {
    let f = fixture();
    let net = model(f.model);
    let mut mismatched = f.graph.clone();
    mismatched.edge_sets.swap(0, 1);
    assert!(
        net.predict(
            &prepare(mismatched),
            InferenceLimits::default(),
            || false,
            None
        )
        .is_err()
    );
    let graph = prepare(f.graph);
    for limits in [
        InferenceLimits {
            maximum_batch_rows: 0,
            ..Default::default()
        },
        InferenceLimits {
            maximum_batch_rows: 65_536,
            ..Default::default()
        },
        InferenceLimits {
            maximum_gather_elements: 1,
            ..Default::default()
        },
        InferenceLimits {
            maximum_resident_elements: 1,
            ..Default::default()
        },
        InferenceLimits {
            maximum_multiply_adds: 1,
            ..Default::default()
        },
    ] {
        assert!(net.predict(&graph, limits, || false, None).is_err());
    }
}

#[test]
fn cancellation_and_trace_failure_leave_model_reusable() {
    let f = fixture();
    let net = model(f.model);
    let graph = prepare(f.graph);
    for after in [0, 2, 15, 40] {
        let calls = Cell::new(0);
        let cancelled = || {
            let n = calls.get();
            calls.set(n + 1);
            n >= after
        };
        let limits = InferenceLimits {
            maximum_batch_rows: 1,
            ..Default::default()
        };
        assert!(matches!(
            net.predict(&graph, limits, cancelled, None),
            Err(Error::Cancelled)
        ));
    }
    struct FailingTrace;
    impl TraceSink for FailingTrace {
        fn record(&mut self, _: Stage, _: &Matrix) -> Result<()> {
            Err(Error::InvalidInput("test trace failure"))
        }
    }
    assert!(
        net.predict(
            &graph,
            InferenceLimits::default(),
            || false,
            Some(&mut FailingTrace)
        )
        .is_err()
    );
    let result = net
        .predict(&graph, InferenceLimits::default(), || false, None)
        .unwrap();
    near(result.normalized_output(), &f.trace.last().unwrap().values);
}

#[test]
fn finite_coefficients_that_overflow_do_not_return_a_prediction() {
    let mut f = fixture();
    let last = f.model.decoder.layers.last_mut().unwrap();
    last.weight.values.fill(f32::MAX);
    last.bias.fill(f32::MAX);
    let net = model(f.model);
    let graph = prepare(f.graph);
    assert!(matches!(
        net.predict(&graph, InferenceLimits::default(), || false, None),
        Err(Error::Numerical(_))
    ));
}

#[test]
fn sparse_hubs_fit_the_exact_compact_budget_and_preserve_batch_results() {
    let f = fixture();
    let mut record = f.graph;
    for (i, set) in record.edge_sets.iter_mut().enumerate() {
        set.edges = vec![[i as u32, i as u32]; 1024];
        let row = set.features.values[..set.features.columns].to_vec();
        set.features.rows = 1024;
        set.features.values = row.repeat(1024);
    }
    let limits = GraphLimits {
        maximum_reduction_indices: 2 * (1024 + 28),
        ..Default::default()
    };
    let graph = PreparedGraph::new(record.clone(), limits, || false).unwrap();
    let stats = graph.reduction_statistics();
    assert_eq!(stats.groups, 4);
    assert_eq!(stats.padded_message_indices, 2048);
    assert_eq!(stats.node_restore_indices, 56);
    assert_eq!(stats.total_indices, limits.maximum_reduction_indices);
    assert_eq!(stats.legacy_padded_message_indices, Some(2 * 28 * 1024));
    assert!(
        PreparedGraph::new(
            record.clone(),
            GraphLimits {
                maximum_reduction_indices: limits.maximum_reduction_indices - 1,
                ..limits
            },
            || false
        )
        .is_err()
    );
    assert!(
        PreparedGraph::new(
            record.clone(),
            GraphLimits {
                maximum_degree: 1023,
                ..limits
            },
            || false
        )
        .is_err()
    );
    let net = model(f.model);
    let expected = net
        .predict(&graph, Default::default(), || false, None)
        .unwrap();
    for maximum_batch_rows in [1, 7, 2048] {
        let actual = net
            .predict(
                &graph,
                InferenceLimits {
                    maximum_batch_rows,
                    ..Default::default()
                },
                || false,
                None,
            )
            .unwrap();
        near(actual.normalized_output(), expected.normalized_output());
    }
    let mut trace = Trace(Vec::new());
    assert!(
        net.predict(
            &graph,
            InferenceLimits {
                maximum_gather_elements: 1024 * 16 - 1,
                ..Default::default()
            },
            || false,
            Some(&mut trace)
        )
        .is_err()
    );
    assert!(trace.0.is_empty());
    for after in [0, 4, 8, 12] {
        let calls = Cell::new(0);
        assert!(matches!(
            PreparedGraph::new(record.clone(), limits, || {
                let n = calls.get();
                calls.set(n + 1);
                n >= after
            }),
            Err(Error::Cancelled)
        ));
    }
}

#[test]
fn resident_budget_includes_full_node_aggregates_and_restoration() {
    let f = fixture();
    let graph = prepare(f.graph);
    let net = model(f.model);
    let mut trace = Trace(Vec::new());
    // This budget admitted the earlier implementation without full aggregates.
    // The new algorithm must reject it before it starts recording model stages.
    assert!(matches!(
        net.predict(
            &graph,
            InferenceLimits {
                maximum_resident_elements: 16_000,
                ..Default::default()
            },
            || false,
            Some(&mut trace)
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(trace.0.is_empty());
}
