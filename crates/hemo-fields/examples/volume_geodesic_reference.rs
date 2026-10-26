//! Geometry-only native graph witness. Explicit source scale remains unverified.
//! Requests supply vertex selections; no field or boundary trace is decoded.
use hemo_geom::{
    geodesic::{GraphLimits, QueryLimits, QuotientLimits, VolumeEdgeGraph},
    volume::VolumeLimits,
};
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use serde::Deserialize;
use serde_json::json;
use std::{
    collections::BTreeSet,
    fs::File,
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    schema: String,
    source_units_status: String,
    metres_per_source_unit: f64,
    selected_vertices: Vec<u32>,
    groups: Vec<Group>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Group {
    label: u32,
    vertices: Vec<u32>,
}
fn read(path: &Path, limit: usize) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut bytes = Vec::new();
    File::open(path)?
        .take(limit as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > limit {
        return Err("input byte limit".into());
    }
    Ok(bytes)
}
fn binary<const N: usize>(
    path: &Path,
    values: impl Iterator<Item = [u8; N]>,
) -> std::io::Result<()> {
    let mut f = BufWriter::new(
        std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)?,
    );
    for value in values {
        f.write_all(&value)?;
    }
    f.flush()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err("usage: volume_geodesic_reference INPUT.vtu REQUEST.json NEW_DIRECTORY".into());
    }
    let r: Request = serde_json::from_slice(&read(Path::new(&args[1]), 16_000_000)?)?;
    if r.schema != "hemo-volume-geodesic-reference-v1"
        || r.source_units_status != "declared_unverified"
        || !r.metres_per_source_unit.is_finite()
        || r.metres_per_source_unit <= 0.
        || !(1..=8192).contains(&r.selected_vertices.len())
        || r.selected_vertices.iter().collect::<BTreeSet<_>>().len() != r.selected_vertices.len()
        || !(1..=32).contains(&r.groups.len())
        || r.groups
            .iter()
            .map(|g| g.label)
            .collect::<BTreeSet<_>>()
            .len()
            != r.groups.len()
        || r.groups
            .iter()
            .any(|g| g.vertices.is_empty() || g.vertices.len() > 1_000_000)
    {
        return Err("invalid geodesic reference request".into());
    }
    let out = Path::new(&args[2]);
    if out.exists() {
        return Err("output must not exist".into());
    }
    let start = Instant::now();
    let source = read_tetrahedral(
        &read(Path::new(&args[0]), 500_000_000)?,
        &[],
        VtuLimits {
            input_bytes: 500_000_000,
            decoded_bytes: 500_000_000,
            vertices: 1_000_000,
            cells: 5_000_000,
            selected_arrays: 0,
        },
        || false,
    )?;
    let volume = source.into_si(
        r.metres_per_source_unit,
        VolumeLimits {
            maximum_vertices: 1_000_000,
            maximum_cells: 5_000_000,
            maximum_face_records: 20_000_000,
            ..Default::default()
        },
        || false,
    )?;
    let n = volume.mesh.vertices_m().len();
    if r.selected_vertices
        .iter()
        .chain(r.groups.iter().flat_map(|g| &g.vertices))
        .any(|&v| v as usize >= n)
        || r.groups
            .iter()
            .any(|g| g.vertices.iter().collect::<BTreeSet<_>>().len() != g.vertices.len())
    {
        return Err("invalid geodesic vertex selection".into());
    }
    let admission_seconds = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let graph = VolumeEdgeGraph::new(
        &volume.mesh,
        GraphLimits {
            maximum_vertices: 1_000_000,
            maximum_edge_candidates: 30_000_000,
            maximum_directed_edges: 16_000_000,
        },
        || false,
    )?;
    let graph_seconds = start.elapsed().as_secs_f64();
    std::fs::create_dir(out)?;
    binary(
        &out.join("positions.f64"),
        graph
            .positions_m()
            .iter()
            .flatten()
            .map(|v| v.to_le_bytes()),
    )?;
    binary(
        &out.join("offsets.u64"),
        graph
            .row_offsets()
            .iter()
            .map(|&v| (v as u64).to_le_bytes()),
    )?;
    binary(
        &out.join("neighbours.u32"),
        graph.neighbour_vertices().iter().map(|v| v.to_le_bytes()),
    )?;
    binary(
        &out.join("lengths.f64"),
        graph.edge_lengths_m().iter().map(|v| v.to_le_bytes()),
    )?;
    let limits = QueryLimits {
        maximum_sources: 1_000_000,
        maximum_edge_visits: 16_000_000,
    };
    let mut records = Vec::new();
    for group in &r.groups {
        let start = Instant::now();
        let paths = graph.shortest_paths(&group.vertices, limits, || false)?;
        if paths.reachable_vertices() != n {
            return Err("unreached volume vertices".into());
        }
        let gradients = paths.local_gradients(&r.selected_vertices, || false)?;
        let query_seconds = start.elapsed().as_secs_f64();
        // Use only validated numeric labels in generated filenames.
        let prefix = format!("group-{}", group.label);
        let mut distances = Vec::with_capacity(n);
        let mut sources = Vec::with_capacity(n);
        let mut predecessors = Vec::with_capacity(n);
        for vertex in 0..n {
            distances.push(paths.distance_m(vertex)?.ok_or("unreachable distance")?);
            sources.push(paths.nearest_source(vertex)?.ok_or("unreachable source")?);
            predecessors.push(paths.predecessor(vertex)?.unwrap_or(u32::MAX));
        }
        binary(
            &out.join(format!("{prefix}-distances.f64")),
            distances.iter().map(|v| v.to_le_bytes()),
        )?;
        binary(
            &out.join(format!("{prefix}-sources.u32")),
            sources.iter().map(|v| v.to_le_bytes()),
        )?;
        binary(
            &out.join(format!("{prefix}-predecessors.u32")),
            predecessors.iter().map(|v| v.to_le_bytes()),
        )?;
        binary(
            &out.join(format!("{prefix}-gradients.f64")),
            gradients.iter().flatten().map(|v| v.to_le_bytes()),
        )?;
        records.push(json!({"label": group.label, "sources": paths.source_vertices(),
            "reachable_vertices": paths.reachable_vertices(), "edge_visits": paths.edge_visits(),
            "maximum_queue_vertices": paths.maximum_queue_vertices(), "query_seconds": query_seconds}));
    }
    let start = Instant::now();
    let paths = graph.shortest_paths(&r.selected_vertices, limits, || false)?;
    let edges = paths.quotient_edges(
        QuotientLimits {
            maximum_edge_candidates: 8_000_000,
            maximum_directed_edges: 1_000_000,
        },
        || false,
    )?;
    let quotient_seconds = start.elapsed().as_secs_f64();
    binary(
        &out.join("quotient.u32"),
        edges.iter().flatten().map(|v| v.to_le_bytes()),
    )?;
    let mut assignments = Vec::with_capacity(n);
    for vertex in 0..n {
        assignments.push(paths.nearest_source(vertex)?.ok_or("unreachable source")?);
    }
    binary(
        &out.join("assignments.u32"),
        assignments.iter().map(|v| v.to_le_bytes()),
    )?;
    let report = json!({"schema": "hemo-volume-geodesic-reference-result-v1",
        "vertices": n, "cells": volume.mesh.cells().len(), "directed_edges": graph.neighbour_vertices().len(),
        "selected_vertices": r.selected_vertices, "quotient_source_vertices": paths.source_vertices(),
        "quotient_directed_edges": edges.len(), "groups": records,
        "metres_per_source_unit": r.metres_per_source_unit, "source_units_status": r.source_units_status,
        "admission_seconds": admission_seconds, "graph_seconds": graph_seconds,
        "quotient_seconds": quotient_seconds, "field_arrays_decoded": false,
        "boundary_traces_loaded": false, "physical_units_verified": false,
        "scientific_acceptance": false, "continuum_geodesic_claim": false});
    serde_json::to_writer_pretty(File::create(out.join("reference.json"))?, &report)?;
    println!(
        "Geometry graph and {} source-group queries exported",
        r.groups.len()
    );
    Ok(())
}
