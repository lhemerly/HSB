//! Automatic disk-selection replay with explicit, unverified conversion scales.
use hemo_core::{
    Pressure, Velocity,
    uom::si::{pressure::pascal, velocity::meter_per_second},
};
use hemo_fields::interior_section::{InteriorSection, SectionLimits};
use hemo_fields::section_selection::{DiskSelectionLimits, select_disk_cells};
use hemo_geom::volume::VolumeLimits;
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};
use serde::Deserialize;
use serde_json::json;
use std::{collections::BTreeSet, fs::File, io::Read, path::Path, time::Instant};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    schema: String,
    source_units_status: String,
    metres_per_source_unit: f64,
    velocity_to_m_s: f64,
    pressure_to_pa: f64,
    snapshots: Vec<Snapshot>,
    sections: Vec<Section>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Snapshot {
    id: String,
    velocity_array: String,
    pressure_array: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Section {
    name: String,
    origin_source: [f64; 3],
    normal: [f64; 3],
    tolerance_source: f64,
    radius_source: f64,
    cells: Vec<u32>,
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

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err("usage: interior_disk_reference INPUT.vtu REQUEST.json NEW.json".into());
    }
    let r: Request = serde_json::from_slice(&read(Path::new(&args[1]), 2_000_000)?)?;
    if r.schema != "hemo-interior-disk-reference-v1"
        || r.source_units_status != "declared_unverified"
        || [
            r.metres_per_source_unit,
            r.velocity_to_m_s,
            r.pressure_to_pa,
        ]
        .iter()
        .any(|x| !x.is_finite() || *x <= 0.)
        || r.snapshots.len() != 3
        || r.sections.is_empty()
        || r.sections.len() > 16
        || r.snapshots.iter().any(|x| {
            x.id.is_empty()
                || x.id.len() > 64
                || x.velocity_array.is_empty()
                || x.pressure_array.is_empty()
        })
        || r.snapshots
            .iter()
            .map(|x| &x.id)
            .collect::<BTreeSet<_>>()
            .len()
            != r.snapshots.len()
        || r.sections.iter().any(|s| {
            s.name.is_empty() || s.name.len() > 64 || s.cells.is_empty() || s.cells.len() > 100_000
        })
        || r.sections
            .iter()
            .map(|s| &s.name)
            .collect::<BTreeSet<_>>()
            .len()
            != r.sections.len()
    {
        return Err("invalid section reference request".into());
    }
    let out = Path::new(&args[2]);
    if out.exists() {
        return Err("output must not exist".into());
    }
    let selections: Vec<_> = r
        .snapshots
        .iter()
        .flat_map(|s| {
            [
                PointArrayRequest {
                    name: &s.velocity_array,
                    components: 3,
                },
                PointArrayRequest {
                    name: &s.pressure_array,
                    components: 1,
                },
            ]
        })
        .collect();
    let limits = VtuLimits {
        input_bytes: 500_000_000,
        decoded_bytes: 500_000_000,
        vertices: 1_000_000,
        cells: 5_000_000,
        selected_arrays: 6,
    };
    let start = Instant::now();
    let source = read_tetrahedral(
        &read(Path::new(&args[0]), limits.input_bytes)?,
        &selections,
        limits,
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
    let mesh = &volume.mesh;
    let mut velocities = Vec::new();
    let mut pressures = Vec::new();
    for i in 0..3 {
        velocities.push(
            volume.point_arrays()[2 * i]
                .values()
                .as_chunks::<3>()
                .0
                .iter()
                .map(|v| v.map(|x| Velocity::new::<meter_per_second>(x * r.velocity_to_m_s)))
                .collect::<Vec<_>>(),
        );
        pressures.push(
            volume.point_arrays()[2 * i + 1]
                .values()
                .iter()
                .map(|&p| Pressure::new::<pascal>(p * r.pressure_to_pa))
                .collect::<Vec<_>>(),
        );
    }
    let mut sections = Vec::new();
    for request in &r.sections {
        let selection_start = Instant::now();
        let selected = select_disk_cells(
            mesh,
            request.origin_source.map(|x| x * r.metres_per_source_unit),
            request.normal,
            request.radius_source * r.metres_per_source_unit,
            request.tolerance_source * r.metres_per_source_unit,
            DiskSelectionLimits::default(),
            || false,
        )?;
        let selection_wall_seconds = selection_start.elapsed().as_secs_f64();
        let section = InteriorSection::new(
            mesh,
            &selected,
            request.origin_source.map(|x| x * r.metres_per_source_unit),
            request.normal,
            request.tolerance_source * r.metres_per_source_unit,
            SectionLimits::default(),
            || false,
        )?;
        let observations = (0..3)
            .map(|i| section.observe(&velocities[i], &pressures[i], || false))
            .collect::<Result<Vec<_>, _>>()?;
        let compare = section.compare(
            &velocities[0],
            &pressures[0],
            &velocities[2],
            &pressures[2],
            || false,
        )?;
        let selected_cells = selected
            .iter()
            .map(|&i| mesh.cells()[i as usize])
            .collect::<Vec<_>>();
        sections.push(json!({"name":request.name,"area_m2":section.area_m2(),"polygon_count":section.polygon_count(),
            "boundary_edges":section.boundary_edges(),"internal_edges":section.internal_edges(),"selected_cell_vertices":selected_cells,"selected_cells":selected,"selection_wall_seconds":selection_wall_seconds,
            "observations":observations.iter().enumerate().map(|(i,x)|json!({"id":r.snapshots[i].id,"signed_flow_m3_s":x.signed_flow_m3_s,
                "mean_pressure_pa":x.mean_pressure_pa,"signed_pressure_power_w":x.signed_pressure_power_w})).collect::<Vec<_>>(),
            "velocity_endpoint_relative_l2":compare.velocity_relative_l2,"pressure_endpoint_mean_free_relative_l2":compare.mean_free_pressure_relative_l2}));
    }
    let result = json!({"schema":r.schema,"source_units_status":r.source_units_status,"metres_per_source_unit":r.metres_per_source_unit,
        "velocity_to_m_s":r.velocity_to_m_s,"pressure_to_pa":r.pressure_to_pa,"points":mesh.vertices_m().len(),"cells":mesh.cells().len(),
        "sections":sections,"physical_units_verified":false,"timestamps_verified":false,"closed_subdomain_constructed":false,
        "clinical_validation":false,"wall_seconds":start.elapsed().as_secs_f64()});
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out)?;
    serde_json::to_writer_pretty(file, &result)?;
    println!(
        "Replayed {} sections on {} tetrahedra",
        r.sections.len(),
        mesh.cells().len()
    );
    Ok(())
}
