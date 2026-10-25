use hemo_core::Error;
use hemo_surrogate_3d::{
    CpuBackend, InferenceOptions, PreparationLimits, PreparedGraph, Segnn, TraceSink, contract::*,
};
use std::cell::Cell;

fn graph() -> GraphRecord {
    let positions = vec![[0., 0., 0.], [0.1, 0.02, 0.], [0.05, 0.09, 0.04]];
    let edges = vec![[0, 1], [1, 0], [0, 2], [2, 0], [1, 2], [2, 1]];
    GraphRecord {
        schema: SCHEMA.into(),
        units: SourceUnits::UnspecifiedSourceUnits,
        features: vec![[0.1, -0.2, 0.3, 0.4, 0.1, 0.2, -0.2, 0.6, 0.2]; 3],
        scales: std::array::from_fn(|i| ScaleRecord {
            positions: positions.clone(),
            edges: edges.clone(),
            cluster: (i != 0).then_some(vec![0, 1, 2]),
        }),
    }
}

// Procedural coefficients exercise the fixed architecture without shipping an
// external checkpoint or asserting that these unit-test tensors are trained.
fn product(input: usize, output: usize, gated: bool) -> TensorProduct {
    TensorProduct {
        input,
        output,
        matrices: std::array::from_fn(|c| {
            (0..input * output)
                .map(|i| (((i + 3 * c) % 13) as f32 - 6.) * 0.001)
                .collect()
        }),
        bias: vec![0.01; output],
        gate: gated.then_some(Gate {
            scalar_factor: 1.6791768,
            gate_factor: 1.8467056,
        }),
    }
}

fn model() -> ModelRecord {
    ModelRecord {
        schema: SCHEMA.into(),
        checkpoint_sha256: CHECKPOINT_SHA256.into(),
        upstream_commit: UPSTREAM_COMMIT.into(),
        units: SourceUnits::UnspecifiedSourceUnits,
        embedding: product(9, 24, false),
        layers: std::array::from_fn(|i| {
            let n = if i == 5 || i == 6 { 48 } else { 24 };
            let norm = (i < 7).then_some(Normalization {
                weight: vec![1.1; 24],
                bias: (0..24).map(|j| if j < 12 { 0.003 } else { 0.0 }).collect(),
                epsilon: 1e-5,
            });
            MessageLayer {
                message_layer_1: product(2 * n + 1, 28, true),
                message_layer_2: product(24, 28, true),
                update_layer_1: product(n + 24, 28, true),
                update_layer_2: product(24, 24, false),
                dim_adapt_layer: product(n, 24, false),
                feature_norm: norm.clone(),
                message_norm: norm,
            }
        }),
        ambient: [product(24, 28, true), product(24, 3, false)],
    }
}

#[test]
fn graph_admission_rejects_bad_indices_and_empty_neighborhoods() {
    assert_eq!(
        PreparedGraph::new(graph(), Default::default())
            .unwrap()
            .scale_sizes(),
        vec![(3, 6); 3]
    );
    let mut bad = graph();
    bad.scales[0].edges[0] = [0, 3];
    assert!(matches!(
        PreparedGraph::new(bad, Default::default()),
        Err(Error::InvalidInput(_))
    ));
    let mut bad = graph();
    bad.scales[0].edges[0] = [0, 0];
    assert!(PreparedGraph::new(bad, Default::default()).is_err());
    let mut bad = graph();
    bad.scales[0].edges.retain(|e| e[1] != 2);
    assert!(PreparedGraph::new(bad, Default::default()).is_err());
    let mut bad = graph();
    bad.scales[1].cluster = Some(vec![0, 0, 1]);
    assert!(PreparedGraph::new(bad, Default::default()).is_err());
}

#[test]
fn graph_rejects_nonfinite_degenerate_or_inconsistent_input() {
    let mut bad = graph();
    bad.features[0][3] = f32::NAN;
    assert!(PreparedGraph::new(bad, Default::default()).is_err());
    let mut bad = graph();
    bad.scales[0].positions[1] = bad.scales[0].positions[0];
    assert!(PreparedGraph::new(bad, Default::default()).is_err());
    let mut bad = graph();
    bad.scales[0].positions[0][0] = f32::MAX;
    assert!(PreparedGraph::new(bad, Default::default()).is_err());
    let mut bad = graph();
    bad.scales[2].cluster = Some(vec![0, 1]);
    assert!(PreparedGraph::new(bad, Default::default()).is_err());
    let mut bad = graph();
    bad.schema = "other".into();
    assert!(matches!(
        PreparedGraph::new(bad, Default::default()),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn graph_resource_limits_bound_all_scales_and_reduction_expansion() {
    for limits in [
        PreparationLimits {
            maximum_nodes: 8,
            ..Default::default()
        },
        PreparationLimits {
            maximum_edges: 17,
            ..Default::default()
        },
        PreparationLimits {
            maximum_degree: 1,
            ..Default::default()
        },
        PreparationLimits {
            maximum_reduction_indices: 23,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            PreparedGraph::new(graph(), limits),
            Err(Error::ResourceLimit(_))
        ));
    }
}

#[test]
fn model_admission_checks_identity_shapes_normalization_and_finiteness() {
    let mut bad = model();
    bad.layers[0].message_layer_1.input = 48;
    assert!(Segnn::<CpuBackend>::new(bad, Default::default()).is_err());
    let mut bad = model();
    bad.ambient[1].matrices[0][0] = f32::INFINITY;
    assert!(Segnn::<CpuBackend>::new(bad, Default::default()).is_err());
    let mut bad = model();
    bad.layers[7].feature_norm = bad.layers[0].feature_norm.clone();
    assert!(Segnn::<CpuBackend>::new(bad, Default::default()).is_err());
    let mut bad = model();
    bad.embedding.gate = Some(Gate {
        scalar_factor: 1.,
        gate_factor: 1.,
    });
    assert!(Segnn::<CpuBackend>::new(bad, Default::default()).is_err());
    let mut bad = model();
    bad.checkpoint_sha256 = "unidentified".into();
    assert!(matches!(
        Segnn::<CpuBackend>::new(bad, Default::default()),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn cancellation_and_bad_options_never_return_partial_predictions() {
    let model = Segnn::<CpuBackend>::new(model(), Default::default()).unwrap();
    let graph = PreparedGraph::new(graph(), Default::default()).unwrap();
    assert!(matches!(
        model.predict(&graph, Default::default(), || true, None),
        Err(Error::Cancelled)
    ));
    let calls = Cell::new(0);
    let result = model.predict(
        &graph,
        InferenceOptions {
            maximum_batch_rows: 1,
            ..Default::default()
        },
        || {
            calls.set(calls.get() + 1);
            calls.get() > 4
        },
        None,
    );
    assert!(matches!(result, Err(Error::Cancelled)));
    assert!(
        model
            .predict(
                &graph,
                InferenceOptions {
                    maximum_batch_rows: 0,
                    ..Default::default()
                },
                || false,
                None
            )
            .is_err()
    );
}

#[test]
fn small_batches_preserve_nonzero_predictions_and_trace_order() {
    struct Trace(Vec<&'static str>);
    impl TraceSink for Trace {
        fn record(
            &mut self,
            name: &'static str,
            rows: usize,
            cols: usize,
            values: &[f32],
        ) -> hemo_core::Result<()> {
            assert_eq!(values.len(), rows * cols);
            self.0.push(name);
            Ok(())
        }
    }
    let model = Segnn::<CpuBackend>::new(model(), Default::default()).unwrap();
    let graph = PreparedGraph::new(graph(), Default::default()).unwrap();
    let a = model
        .predict(&graph, Default::default(), || false, None)
        .unwrap();
    let mut trace = Trace(Vec::new());
    let b = model
        .predict(
            &graph,
            InferenceOptions {
                maximum_batch_rows: 1,
                maximum_gather_elements: 48,
            },
            || false,
            Some(&mut trace),
        )
        .unwrap();
    assert_eq!(a.source_units, SourceUnits::UnspecifiedSourceUnits);
    assert_eq!(a.vectors.len(), 3);
    for (a, b) in a.vectors.iter().flatten().zip(b.vectors.iter().flatten()) {
        assert!((a - b).abs() < 1e-7);
        assert!(a.abs() > 1e-5);
    }
    assert_eq!(
        trace.0,
        vec![
            "embedding",
            "layer0",
            "layer1",
            "layer2",
            "layer3",
            "layer4",
            "layer5",
            "layer6",
            "layer7",
            "ambient0",
            "ambient1"
        ]
    );
}

#[test]
fn nonfinite_computation_and_trace_failures_propagate() {
    let mut bad = model();
    bad.ambient[1].matrices[0].fill(f32::MAX);
    bad.ambient[1].bias.fill(f32::MAX);
    let model = Segnn::<CpuBackend>::new(bad, Default::default()).unwrap();
    let graph = PreparedGraph::new(graph(), Default::default()).unwrap();
    assert!(matches!(
        model.predict(&graph, Default::default(), || false, None),
        Err(Error::Numerical(_))
    ));
    struct Fail;
    impl TraceSink for Fail {
        fn record(
            &mut self,
            _: &'static str,
            _: usize,
            _: usize,
            _: &[f32],
        ) -> hemo_core::Result<()> {
            Err(Error::Cancelled)
        }
    }
    assert!(matches!(
        model.predict(&graph, Default::default(), || false, Some(&mut Fail)),
        Err(Error::Cancelled)
    ));
}

#[test]
fn wire_records_reject_unknown_fields() {
    let mut value = serde_json::to_value(graph()).unwrap();
    value["patient_name"] = serde_json::json!("not part of tensor contract");
    assert!(serde_json::from_value::<GraphRecord>(value).is_err());
}
