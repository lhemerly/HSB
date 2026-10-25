//! Synthetic workload only. Reports actual GPU timestamps separately from the
//! validated operation, with raw samples and numerical parity against f64 CPU.
#[path = "../tests/common/mod.rs"]
mod common;
use hemo_geom::Vector3;
use hemo_intervene::{
    CpuDeformer, DeformationOptions, ExpansionField, MeshDeformer, gpu::GpuDeformer,
};
use serde_json::json;
use std::time::Instant;

fn summary(values: &[f64]) -> serde_json::Value {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    json!({ "min": sorted[0], "median": sorted[sorted.len() / 2], "p95": sorted[(0.95 * sorted.len() as f64).ceil() as usize - 1], "max": sorted[sorted.len() - 1] })
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args()
        .skip(1)
        .map(|a| a.parse::<usize>())
        .collect::<Result<Vec<_>, _>>()?;
    if args.len() > 4 {
        return Err("usage: benchmark_deformation [rings around capsules samples]".into());
    }
    let rings = args.first().copied().unwrap_or(781);
    let around = args.get(1).copied().unwrap_or(128);
    let segments = args.get(2).copied().unwrap_or(32);
    let samples = args.get(3).copied().unwrap_or(30);
    if !(3..=4000).contains(&rings)
        || !(8..=512).contains(&around)
        || !(1..=64).contains(&segments)
        || !(5..=100).contains(&samples)
    {
        return Err(
            "benchmark bounds: rings 3..4000, around 8..512, capsules 1..64, samples 5..100".into(),
        );
    }
    let (surface, field, weights) = common::fixture(rings, around, segments, Vector3::zeros());
    // At this axial resolution a 0.1 mm blend folds faces during large
    // expansion; that rejected case is retained as a regression test. This
    // accepted timing case uses a wider, explicitly reported geometric blend.
    let field = ExpansionField::new(
        field.capsules().to_vec(),
        if segments > 1 { 0.001 } else { 0.0 },
    )?;
    let baseline = surface.mesh().vertices().to_vec();
    let setup = Instant::now();
    let gpu = GpuDeformer::new()?;
    let setup_seconds = setup.elapsed().as_secs_f64();
    if !gpu.identity().timestamp_queries {
        return Err("benchmark requires real GPU timestamp queries".into());
    }
    let options = DeformationOptions::default();
    let cpu_options = DeformationOptions {
        tolerance_m: 1e-9,
        ..options
    };
    let cpu = CpuDeformer.deform(&surface, &field, &weights, cpu_options)?;
    let first = gpu.deform(&surface, &field, &weights, options)?;
    let warmed = gpu.deform(&surface, &field, &weights, options)?;
    let errors = cpu
        .surface
        .mesh()
        .vertices()
        .iter()
        .zip(warmed.surface.mesh().vertices())
        .map(|(a, b)| (a - b).norm())
        .collect::<Vec<_>>();
    let max_error = errors.iter().copied().fold(0.0_f64, f64::max);
    if max_error > options.tolerance_m {
        return Err("CPU/GPU parity failed".into());
    }
    let prep = Instant::now();
    let prepared = gpu.prepare(&surface, &weights)?;
    let preparation_seconds = prep.elapsed().as_secs_f64();
    for _ in 0..3 {
        gpu.deform_prepared(&prepared, &field, options)?;
    }
    let mut gpu_seconds = Vec::new();
    let mut validated_seconds = Vec::new();
    let mut moved_vertices = None;
    for _ in 0..samples {
        let result = gpu.deform_prepared(&prepared, &field, options)?;
        gpu_seconds.push(
            result
                .stats
                .gpu_compute_seconds
                .ok_or("missing timestamp")?,
        );
        validated_seconds.push(result.stats.elapsed_seconds);
        moved_vertices = Some(result.stats.moved_vertices);
    }
    if surface.mesh().vertices() != baseline {
        return Err("baseline mutated".into());
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema": "hemo-intervene-benchmark-v1", "fixture": "synthetic_40mm_stenosed_open_tube",
            "hardware": gpu.identity(), "build": if cfg!(debug_assertions) { "debug" } else { "release" },
            "vertices": baseline.len(), "triangles": surface.mesh().triangles().len(), "capsules": segments,
            "moved_vertices": moved_vertices, "warmup_prepared_operations": 3, "samples": samples,
        "tolerance_m": options.tolerance_m, "cpu_reference_tolerance_m": cpu_options.tolerance_m,
        "target_radius_m": 0.0025, "blend_m": field.blend_m(),
            "cpu_gpu_maximum_error_m": max_error,
            "cpu_gpu_rms_error_m": (errors.iter().map(|e| e * e).sum::<f64>() / errors.len() as f64).sqrt(),
            "gpu_setup_seconds": setup_seconds, "cpu_reference_seconds": cpu.stats.elapsed_seconds,
            "first_full_operation_seconds": first.stats.elapsed_seconds,
            "warmed_full_operation_seconds": warmed.stats.elapsed_seconds,
            "baseline_preparation_seconds": preparation_seconds,
            "gpu_compute_seconds_summary": summary(&gpu_seconds), "gpu_compute_seconds_samples": gpu_seconds,
            "validated_prepared_operation_seconds_summary": summary(&validated_seconds),
            "validated_prepared_operation_seconds_samples": validated_seconds,
            "baseline_preserved": true, "clinical_accuracy_evidence": false,
            "timing_scope": "GPU timestamps cover the compute pass only. Full operation includes baseline upload, dispatch, readback, f64 residual checks, face checks and output construction. Prepared timings exclude baseline upload, but include field/control upload and all output validation. Adapter/pipeline setup is separate."
        }))?
    );
    Ok(())
}
