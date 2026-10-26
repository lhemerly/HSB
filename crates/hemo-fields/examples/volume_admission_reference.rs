//! Geometry-only research admission with explicit bounded capacity for larger references.
//! Uses the unchanged native VTU and tetrahedral admission interfaces and tolerances.
use hemo_geom::volume::VolumeLimits;
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};
use serde::Deserialize;
use serde_json::json;
use std::{
    fs::File,
    io::{BufWriter, Read, Write},
    path::Path,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Fields {
    schema: String,
    point_arrays: Vec<Selection>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Selection {
    name: String,
    components: usize,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if !(3..=4).contains(&args.len()) {
        return Err(
            "usage: volume_admission_reference INPUT.vtu METRES_PER_SOURCE_UNIT NEW_REPORT.json [FIELDS.json]"
                .into(),
        );
    }
    let scale: f64 = args[1]
        .to_str()
        .ok_or("coordinate scale must be UTF-8")?
        .parse()?;
    if !scale.is_finite() || scale <= 0. {
        return Err("coordinate scale must be finite and positive".into());
    }
    let out = Path::new(&args[2]);
    if out.exists() {
        return Err("admission output must not exist".into());
    }
    let fields = if args.len() == 4 {
        let mut bytes = Vec::new();
        File::open(Path::new(&args[3]))?
            .take(65_537)
            .read_to_end(&mut bytes)?;
        if bytes.len() > 65_536 {
            return Err("field request byte limit".into());
        }
        let request: Fields = serde_json::from_slice(&bytes)?;
        if request.schema != "hemo-volume-admission-fields-v1" || request.point_arrays.len() > 6 {
            return Err("field request schema or count".into());
        }
        request.point_arrays
    } else {
        Vec::new()
    };
    let selections: Vec<_> = fields
        .iter()
        .map(|field| PointArrayRequest {
            name: &field.name,
            components: field.components,
        })
        .collect();
    let limits = VtuLimits {
        input_bytes: 500_000_000,
        decoded_bytes: 500_000_000,
        vertices: 1_000_000,
        cells: 5_000_000,
        selected_arrays: 6,
    };
    let mut input = Vec::new();
    File::open(Path::new(&args[0]))?
        .take(limits.input_bytes as u64 + 1)
        .read_to_end(&mut input)?;
    if input.len() > limits.input_bytes {
        return Err("input byte limit".into());
    }
    let source = read_tetrahedral(&input, &selections, limits, || false)?;
    let volume = source.into_si(
        scale,
        VolumeLimits {
            maximum_vertices: 1_000_000,
            maximum_cells: 5_000_000,
            maximum_face_records: 20_000_000,
            ..Default::default()
        },
        || false,
    )?;
    let mesh = &volume.mesh;
    let mut arrays = Vec::new();
    for (index, array) in volume.point_arrays().iter().enumerate() {
        let path = out.with_extension(format!("array-{index:03}.f64"));
        let mut output = BufWriter::new(
            std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&path)?,
        );
        for value in array.values() {
            output.write_all(&value.to_le_bytes())?;
        }
        output.flush()?;
        arrays.push(
            json!({"name": array.name(), "components": array.components(),
            "scalars": array.values().len(), "path": path, "units": "unchanged_source_units"}),
        );
    }
    let report = json!({
        "schema": "hemo-volume-admission-reference-v1",
        "points": mesh.vertices_m().len(), "cells": mesh.cells().len(),
        "boundary_faces": mesh.boundary_faces().len(),
        "volume_m3": mesh.cell_geometry().iter().map(|cell| cell.volume_m3()).sum::<f64>(),
        "boundary_area_m2": mesh.boundary_faces().iter().map(|face| face.area_m2()).sum::<f64>(),
        "metres_per_source_unit": scale,
        "limits": {"input_bytes": 500_000_000, "decoded_bytes": 500_000_000,
            "vertices": 1_000_000, "cells": 5_000_000, "face_records": 20_000_000,
            "minimum_relative_determinant": VolumeLimits::default().minimum_relative_determinant},
        "field_arrays_decoded": !selections.is_empty(), "point_arrays": arrays,
        "physical_units_verified": false,
        "nonadjacent_cell_nonintersection_certified": false,
        "scientific_acceptance": false
    });
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out)?;
    serde_json::to_writer_pretty(file, &report)?;
    println!(
        "Geometry admitted; {} selected point field arrays decoded",
        selections.len()
    );
    Ok(())
}
