//! Fixed synthetic U-mesh selected-cut scale fixture; not a clinical model.
use std::{
    fs::{self, File, OpenOptions},
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    time::Instant,
};

use hemo_core::{
    DynamicViscosity, Pressure, Velocity,
    blood::ViscosityModel,
    uom::si::{dynamic_viscosity::pascal_second, pressure::pascal, velocity::meter_per_second},
};
use hemo_fields::{
    FieldLimits,
    cut_transfer::{TransferLimits, transfer},
};
use hemo_geom::{
    Point3,
    tetra_conforming_cut::{
        BoundarySource, CutLimits, SelectedCutLimits, SelectedCutPlane, VertexSource, cut_selected,
    },
    volume::{TetrahedralMesh, VolumeLimits},
};
use serde_json::json;

fn file(path: &Path) -> io::Result<BufWriter<File>> {
    Ok(BufWriter::new(
        OpenOptions::new().write(true).create_new(true).open(path)?,
    ))
}
fn u32s(path: &Path, rows: impl IntoIterator<Item = u32>) -> io::Result<()> {
    let mut out = file(path)?;
    for x in rows {
        out.write_all(&x.to_le_bytes())?;
    }
    out.flush()
}
fn f64s(path: &Path, rows: impl IntoIterator<Item = f64>) -> io::Result<()> {
    let mut out = file(path)?;
    for x in rows {
        out.write_all(&x.to_le_bytes())?;
    }
    out.flush()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: selected_cut_scale <8|16|24|44> <new-output-directory>".into());
    }
    let n: usize = args[1].parse()?;
    if ![8, 16, 24, 44].contains(&n) {
        return Err("unsupported fixed subdivision".into());
    }
    let out = PathBuf::from(&args[2]);
    fs::create_dir(&out)?;
    let start = Instant::now();
    let width = 3 * n + 1;
    let depth = n + 1;
    let mut dense = vec![u32::MAX; width * width * depth];
    let mut vertices = Vec::new();
    let mut cells = Vec::with_capacity(42 * n * n * n);
    for x in 0..3 * n {
        for y in 0..3 * n {
            if x / n == 1 && y / n != 2 {
                continue;
            }
            for z in 0..n {
                for axes in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut xyz = [x, y, z];
                    let mut cell = [0; 4];
                    for (i, slot) in cell.iter_mut().enumerate() {
                        if i > 0 {
                            xyz[axes[i - 1]] += 1;
                        }
                        let index = (xyz[0] * width + xyz[1]) * depth + xyz[2];
                        if dense[index] == u32::MAX {
                            dense[index] = u32::try_from(vertices.len())?;
                            vertices.push(Point3::new(
                                xyz[0] as f64 / n as f64,
                                xyz[1] as f64 / n as f64,
                                xyz[2] as f64 / n as f64,
                            ));
                        }
                        *slot = dense[index];
                    }
                    cells.push(cell);
                }
            }
        }
    }
    drop(dense);
    let generated = start.elapsed().as_secs_f64();
    let large = n == 44;
    let volume_limits = VolumeLimits {
        maximum_vertices: if large { 1_500_000 } else { 500_000 },
        maximum_cells: if large { 5_000_000 } else { 1_500_000 },
        maximum_face_records: if large { 20_000_000 } else { 6_000_000 },
        ..Default::default()
    };
    let source = TetrahedralMesh::new(vertices, cells, volume_limits, || false)?;
    let admitted = start.elapsed().as_secs_f64();
    let cut_y = 0.301234567;
    let seed = source
        .cells()
        .iter()
        .position(|c| {
            let p = c.map(|v| source.vertices_m()[v as usize]);
            p.iter().all(|v| v.x <= 1.)
                && p.iter().any(|v| v.y < cut_y)
                && p.iter().any(|v| v.y > cut_y)
        })
        .ok_or("seed not found")? as u32;
    let selected_limits = SelectedCutLimits {
        mesh: CutLimits {
            maximum_input_cells: if large { 4_000_000 } else { 1_000_000 },
            maximum_input_vertices: if large { 1_000_000 } else { 250_000 },
            output: volume_limits,
        },
        maximum_face_records: if large { 16_000_000 } else { 4_000_000 },
        maximum_domains: 16,
        maximum_total_output_cells: if large { 4_500_000 } else { 1_500_000 },
        maximum_total_output_vertices: if large { 2_000_000 } else { 500_000 },
    };
    let result = cut_selected(
        &source,
        SelectedCutPlane {
            origin_m: [0.5, cut_y, 0.5],
            normal: [0., 1., 0.],
            disk_radius_m: 0.8,
        },
        seed,
        Default::default(),
        selected_limits,
        || false,
    )?;
    let cut_time = start.elapsed().as_secs_f64();
    let velocities: Vec<_> = source
        .vertices_m()
        .iter()
        .map(|_| [0., 2., 0.].map(Velocity::new::<meter_per_second>))
        .collect();
    let pressures: Vec<_> = source
        .vertices_m()
        .iter()
        .map(|p| Pressure::new::<pascal>(100. + 3. * p.x + 5. * p.y - 2. * p.z))
        .collect();
    let transfers: Vec<_> = result
        .domains()
        .iter()
        .map(|d| {
            transfer(
                d,
                &velocities,
                Some(&pressures),
                TransferLimits {
                    maximum_source_vertices: if large { 1_000_000 } else { 250_000 },
                    maximum_output_vertices: if large { 1_500_000 } else { 500_000 },
                },
                || false,
            )
        })
        .collect::<Result<_, _>>()?;
    let fields: Vec<_> = transfers
        .iter()
        .map(|t| {
            t.evaluate(
                ViscosityModel::Newtonian {
                    viscosity: DynamicViscosity::new::<pascal_second>(0.004),
                },
                FieldLimits {
                    maximum_cells: if large { 5_000_000 } else { 1_500_000 },
                    maximum_boundary_faces: if large { 2_000_000 } else { 1_000_000 },
                },
                || false,
            )
        })
        .collect::<Result<_, _>>()?;
    let mut flow = [0.; 2];
    let mut max_pressure_difference = 0_f64;
    for p in result.cap_pairs() {
        let a = fields[p.positive.domain].boundary()[p.positive.boundary_face as usize];
        let b = fields[p.negative.domain].boundary()[p.negative.boundary_face as usize];
        flow[0] += a.outward_flow_m3_s;
        flow[1] += b.outward_flow_m3_s;
        max_pressure_difference = max_pressure_difference.max(
            (a.centroid_pressure_pa.ok_or("missing pressure")?
                - b.centroid_pressure_pa.ok_or("missing pressure")?)
            .abs(),
        );
    }
    let field_time = start.elapsed().as_secs_f64();
    f64s(
        &out.join("source-vertices.f64"),
        source.vertices_m().iter().flat_map(|p| [p.x, p.y, p.z]),
    )?;
    u32s(
        &out.join("source-cells.u32"),
        source.cells().iter().flat_map(|c| *c),
    )?;
    u32s(
        &out.join("source-boundary.u32"),
        source.boundary_faces().iter().flat_map(|f| {
            let v = f.vertices();
            [v[0], v[1], v[2], f.cell()]
        }),
    )?;
    u32s(
        &out.join("selected.u32"),
        result.selected_cells().iter().copied(),
    )?;
    u32s(
        &out.join("cap-pairs.u32"),
        result.cap_pairs().iter().flat_map(|p| {
            [
                p.positive.domain as u32,
                p.positive.boundary_face,
                p.negative.domain as u32,
                p.negative.boundary_face,
            ]
        }),
    )?;
    let mut domain_stats = Vec::new();
    for (i, domain) in result.domains().iter().enumerate() {
        let prefix = format!("domain-{i}");
        f64s(
            &out.join(format!("{prefix}-vertices.f64")),
            domain
                .mesh()
                .vertices_m()
                .iter()
                .flat_map(|p| [p.x, p.y, p.z]),
        )?;
        u32s(
            &out.join(format!("{prefix}-cells.u32")),
            domain.mesh().cells().iter().flat_map(|c| *c),
        )?;
        u32s(
            &out.join(format!("{prefix}-parents.u32")),
            domain.source_cells().iter().copied(),
        )?;
        u32s(
            &out.join(format!("{prefix}-boundary.u32")),
            domain
                .mesh()
                .boundary_faces()
                .iter()
                .zip(domain.boundary_sources())
                .flat_map(|(f, s)| {
                    let v = f.vertices();
                    let id = match s {
                        BoundarySource::CutCap => u32::MAX,
                        BoundarySource::OriginalFace(id) => *id,
                    };
                    [v[0], v[1], v[2], id]
                }),
        )?;
        let sources: Vec<_> = domain
            .vertex_sources()
            .iter()
            .map(|s| match *s {
                VertexSource::Original(v) => ([v, v, v, v], [1., 0., 0., 0.]),
                VertexSource::Edge {
                    vertices: [a, b],
                    fraction,
                } => ([a, b, a, a], [1. - fraction, fraction, 0., 0.]),
                VertexSource::CellInterior { cell, weights } => {
                    (source.cells()[cell as usize], weights)
                }
            })
            .collect();
        u32s(
            &out.join(format!("{prefix}-origins.u32")),
            sources.iter().flat_map(|s| s.0),
        )?;
        f64s(
            &out.join(format!("{prefix}-weights.f64")),
            sources.iter().flat_map(|s| s.1),
        )?;
        domain_stats.push(json!({"vertices":domain.mesh().vertices_m().len(),"cells":domain.mesh().cells().len(),"boundary_faces":domain.mesh().boundary_faces().len(),"volume_m3":domain.mesh().cell_geometry().iter().map(|g|g.volume_m3()).sum::<f64>()}));
    }
    let summary = json!({"schema":"selected-cut-scale-v1","n":n,"seed":seed,"cut_y_m":cut_y,"radius_m":0.8,"source_vertices":source.vertices_m().len(),"source_cells":source.cells().len(),"source_boundary_faces":source.boundary_faces().len(),"selected_cells":result.selected_cells().len(),"cap_pairs":result.cap_pairs().len(),"domains":domain_stats,"cap_flows_m3_s":flow,"max_cap_pressure_difference_pa":max_pressure_difference,"timings_s":{"generation":generated,"source_admitted":admitted,"cut_completed":cut_time,"fields_completed":field_time,"export_completed":start.elapsed().as_secs_f64()},"clinical_validation":false});
    let mut f = file(&out.join("summary.json"))?;
    serde_json::to_writer_pretty(&mut f, &summary)?;
    writeln!(f)?;
    f.flush()?;
    println!("{summary}");
    Ok(())
}
