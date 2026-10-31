//! Export the actual test fixture mesh for a candidate external comparison.
//! Usage: export_br77_slab REFINEMENT NEW_OUTPUT_DIRECTORY
//! Coordinates are meters; CEPS documents centimeter coordinates (scale 100).
//! The cell label does not prove CEPS will assemble the intended stimulus.
#[path = "../tests/common/br77_slab.rs"]
mod br77_slab;

use std::{
    env,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: export_br77_slab REFINEMENT NEW_OUTPUT_DIRECTORY".into());
    }
    let refinement: usize = args[0].to_str().ok_or("invalid refinement")?.parse()?;
    if ![1, 2, 4, 8].contains(&refinement) {
        return Err("refinement must be 1, 2, 4 or 8".into());
    }
    let output = Path::new(&args[1]);
    // No overwrite or implicit deletion: partial exports remain visible on error.
    fs::create_dir(output)?;
    let mesh = br77_slab::box_mesh(
        12 * refinement,
        2 * refinement,
        2 * refinement,
        0.0005 / refinement as f64,
    );
    let points = mesh.vertices_m();
    let cells = mesh.cells();
    let selected: Vec<bool> = cells
        .iter()
        .map(|ids| ids.iter().all(|i| points[*i as usize].x <= 0.0015 + 1e-14))
        .collect();
    let selected_count = selected.iter().filter(|x| **x).count();
    let total_volume: f64 = mesh.cell_geometry().iter().map(|g| g.volume_m3()).sum();
    let selected_volume: f64 = mesh
        .cell_geometry()
        .iter()
        .zip(&selected)
        .filter_map(|(g, s)| s.then_some(g.volume_m3()))
        .sum();
    let mut f = BufWriter::new(File::create(output.join("slab.vtu"))?);
    writeln!(f, "<?xml version=\"1.0\"?>")?;
    writeln!(
        f,
        "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\">",
        points.len(),
        cells.len()
    )?;
    writeln!(
        f,
        "<Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">"
    )?;
    for p in points {
        writeln!(f, "{:.17e} {:.17e} {:.17e}", p.x, p.y, p.z)?;
    }
    writeln!(
        f,
        "</DataArray></Points><Cells><DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">"
    )?;
    for c in cells {
        writeln!(f, "{} {} {} {}", c[0], c[1], c[2], c[3])?;
    }
    writeln!(
        f,
        "</DataArray><DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">"
    )?;
    for i in 1..=cells.len() {
        write!(f, "{} ", 4 * i)?;
    }
    writeln!(
        f,
        "</DataArray><DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">"
    )?;
    for _ in cells {
        write!(f, "10 ")?;
    }
    writeln!(
        f,
        "</DataArray></Cells><CellData><DataArray type=\"Int32\" Name=\"stim_region\" format=\"ascii\">"
    )?;
    for s in &selected {
        write!(f, "{} ", if *s { 1 } else { 2 })?;
    }
    writeln!(
        f,
        "</DataArray></CellData></Piece></UnstructuredGrid></VTKFile>"
    )?;
    f.flush()?;

    // CEPS lists legacy VTK as a readable mesh format; standalone VTU is
    // retained for Heart's decoder and cross-checking. CEPS import remains
    // unverified until run with a pinned CEPS binary.
    let mut legacy = BufWriter::new(File::create(output.join("slab.vtk"))?);
    writeln!(legacy, "# vtk DataFile Version 3.0")?;
    writeln!(legacy, "Heart BR77 slab; coordinates in meters")?;
    writeln!(legacy, "ASCII")?;
    writeln!(legacy, "DATASET UNSTRUCTURED_GRID")?;
    writeln!(legacy, "POINTS {} double", points.len())?;
    for p in points {
        writeln!(legacy, "{:.17e} {:.17e} {:.17e}", p.x, p.y, p.z)?;
    }
    writeln!(legacy, "CELLS {} {}", cells.len(), 5 * cells.len())?;
    for c in cells {
        writeln!(legacy, "4 {} {} {} {}", c[0], c[1], c[2], c[3])?;
    }
    writeln!(legacy, "CELL_TYPES {}", cells.len())?;
    for _ in cells {
        writeln!(legacy, "10")?;
    }
    writeln!(legacy, "CELL_DATA {}", cells.len())?;
    writeln!(legacy, "SCALARS stim_region int 1")?;
    writeln!(legacy, "LOOKUP_TABLE default")?;
    for s in &selected {
        writeln!(legacy, "{}", if *s { 1 } else { 2 })?;
    }
    legacy.flush()?;
    let manifest = format!(
        concat!(
            "{{\n  \"schema\": \"heart-br77-slab-export-v1\",\n",
            "  \"refinement\": {},\n  \"source_length_unit\": \"m\",\n  \"ceps_geometry_scale_candidate\": 100,\n",
            "  \"points\": {},\n  \"tetrahedra\": {},\n  \"stimulated_cells\": {},\n",
            "  \"volume_m3\": {:.17e},\n  \"stimulated_volume_m3\": {:.17e},\n",
            "  \"cell_attribute\": \"stim_region\",\n  \"stimulated_attribute\": 1,\n",
            "  \"other_attribute\": 2,\n  \"external_solver_run\": false\n}}\n"
        ),
        refinement,
        points.len(),
        cells.len(),
        selected_count,
        total_volume,
        selected_volume
    );
    fs::write(output.join("manifest.json"), manifest)?;
    println!(
        "exported {} points and {} cells; CEPS input interpretation remains unverified",
        points.len(),
        cells.len()
    );
    Ok(())
}
