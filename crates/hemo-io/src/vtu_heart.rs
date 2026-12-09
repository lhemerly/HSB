//! VTU fiber attachment and deformed `.vtu`-to-`.glb` simulation frame export.

use crate::Limits;
use crate::heart_gltf::{export_tagged_glb, gltf_y_up_to_canonical};
use crate::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};
use hemo_core::{Error, Length, Result, Time, uom};
use hemo_geom::Point3;
pub use hemo_geom::fibers::{FiberFieldResult, TaggedBoundaryFace, TaggedBoundaryFaces};
use hemo_geom::heart::{CardiacSurfaceTag, TaggedTriangleMesh};
use hemo_geom::volume::{TetrahedralMesh, VolumeLimits};
use nalgebra::Vector3;
use serde::{Deserialize, Serialize};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::collections::HashMap;
use std::fmt::Write as _;

/// Persisted boundary-face tag mapping aligned with a reference [`TetrahedralMesh`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TaggedBoundaryMap {
    pub faces: Vec<TaggedBoundaryFace>,
}

impl TaggedBoundaryMap {
    /// Construct and validate a boundary map (rejecting duplicate or degenerate triangles).
    pub fn new(faces: Vec<TaggedBoundaryFace>) -> Result<Self> {
        let mut seen = HashMap::with_capacity(faces.len());
        for f in &faces {
            let [a, b, c] = f.vertices;
            if a == b || a == c || b == c {
                return Err(Error::InvalidInput(
                    "boundary face contains repeated vertex index",
                ));
            }
            if seen.insert(sorted_tri(f.vertices), f.tag).is_some() {
                return Err(Error::InvalidInput(
                    "duplicate boundary face in tagged boundary map",
                ));
            }
        }
        Ok(Self { faces })
    }

    /// Construct from tags aligned 1-to-1 with `mesh.boundary_faces()`.
    pub fn from_boundary_tags(mesh: &TetrahedralMesh, tags: &[CardiacSurfaceTag]) -> Result<Self> {
        if tags.len() != mesh.boundary_faces().len() {
            return Err(Error::InvalidInput(
                "boundary tag count must match tetrahedral boundary face count",
            ));
        }
        let faces = mesh
            .boundary_faces()
            .iter()
            .zip(tags.iter())
            .map(|(bf, &tag)| TaggedBoundaryFace {
                vertices: bf.vertices(),
                tag,
            })
            .collect();
        Self::new(faces)
    }

    /// Convert to [`TaggedBoundaryFaces`] for `hemo_geom::fibers::generate_fibers`.
    pub fn to_fibers_boundary(&self) -> TaggedBoundaryFaces {
        TaggedBoundaryFaces {
            faces: self.faces.clone(),
        }
    }

    fn lookup_map(&self) -> Result<HashMap<[u32; 3], CardiacSurfaceTag>> {
        let mut map = HashMap::with_capacity(self.faces.len());
        for f in &self.faces {
            if map.insert(sorted_tri(f.vertices), f.tag).is_some() {
                return Err(Error::InvalidInput(
                    "duplicate boundary face in tagged boundary map",
                ));
            }
        }
        Ok(map)
    }
}

/// Metadata and `.glb` payload produced from a deformed `.vtu` simulation frame.
#[derive(Debug, Clone, PartialEq)]
pub struct VtuFrameGlbExport {
    pub glb_bytes: Vec<u8>,
    pub sha256: String,
    pub time_value_s: Option<f64>,
    pub maximum_displacement_m: f64,
    pub coordinate_frame: String,
    pub vertex_count: usize,
    pub triangle_count: usize,
}

impl VtuFrameGlbExport {
    /// Maximum nodal displacement magnitude as a `uom` SI [`Length`].
    pub fn maximum_displacement(&self) -> Length {
        Length::new::<uom::si::length::meter>(self.maximum_displacement_m)
    }

    /// Frame timestamp (when present in `FieldData/TimeValue`) as a `uom` SI [`Time`].
    pub fn time_value(&self) -> Option<Time> {
        self.time_value_s.map(Time::new::<uom::si::time::second>)
    }
}

/// Write an ASCII XML `.vtu` mesh with `FIB_DIR`, `SHEET_DIR`, and `NORMAL_DIR`
/// `Float64` 3-component `<CellData>` arrays compatible with `vtu::read_tetrahedral_with_cell_arrays`
/// and `svMultiPhysics`.
pub fn write_vtu_with_fibers(mesh: &TetrahedralMesh, fibers: &FiberFieldResult) -> Result<Vec<u8>> {
    let n_cells = mesh.cells().len();
    if fibers.fibers.len() != n_cells
        || fibers.sheets.len() != n_cells
        || fibers.normals.len() != n_cells
    {
        return Err(Error::InvalidInput(
            "fiber field vector count must match tetrahedral cell count",
        ));
    }
    for vecs in [&fibers.fibers, &fibers.sheets, &fibers.normals] {
        for v in vecs {
            if v.iter().any(|x| !x.is_finite()) || (v.norm() - 1.0).abs() > 1e-6 {
                return Err(Error::InvalidInput(
                    "fiber basis vectors must be finite unit vectors",
                ));
            }
        }
    }

    let mut xml = String::new();
    writeln!(
        xml,
        "<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n<UnstructuredGrid>\n<Piece NumberOfPoints=\"{}\" NumberOfCells=\"{n_cells}\">",
        mesh.vertices_m().len()
    )
    .map_err(|_| Error::Numerical("vtu formatting failed"))?;

    xml.push_str("<Points>\n<DataArray type=\"Float64\" Name=\"Points\" NumberOfComponents=\"3\" format=\"ascii\">\n");
    for p in mesh.vertices_m() {
        writeln!(xml, "{} {} {}", p.x, p.y, p.z)
            .map_err(|_| Error::Numerical("vtu formatting failed"))?;
    }
    xml.push_str("</DataArray>\n</Points>\n<Cells>\n");

    xml.push_str("<DataArray type=\"Int32\" Name=\"connectivity\" NumberOfComponents=\"1\" format=\"ascii\">\n");
    for c in mesh.cells() {
        writeln!(xml, "{} {} {} {}", c[0], c[1], c[2], c[3])
            .map_err(|_| Error::Numerical("vtu formatting failed"))?;
    }
    xml.push_str("</DataArray>\n<DataArray type=\"Int32\" Name=\"offsets\" NumberOfComponents=\"1\" format=\"ascii\">\n");
    for i in 1..=n_cells {
        writeln!(xml, "{}", 4 * i).map_err(|_| Error::Numerical("vtu formatting failed"))?;
    }
    xml.push_str("</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" NumberOfComponents=\"1\" format=\"ascii\">\n");
    for _ in 0..n_cells {
        xml.push_str("10\n");
    }
    xml.push_str("</DataArray>\n</Cells>\n<PointData>\n");
    xml.push_str("<DataArray type=\"Int32\" Name=\"GlobalNodeID\" NumberOfComponents=\"1\" format=\"ascii\">\n");
    for i in 1..=mesh.vertices_m().len() {
        writeln!(xml, "{i}").map_err(|_| Error::Numerical("vtu formatting failed"))?;
    }
    xml.push_str("</DataArray>\n</PointData>\n<CellData>\n");
    xml.push_str("<DataArray type=\"Int32\" Name=\"GlobalElementID\" NumberOfComponents=\"1\" format=\"ascii\">\n");
    for i in 1..=n_cells {
        writeln!(xml, "{i}").map_err(|_| Error::Numerical("vtu formatting failed"))?;
    }
    xml.push_str("</DataArray>\n");

    for (name, vecs) in [
        ("FIB_DIR", &fibers.fibers),
        ("SHEET_DIR", &fibers.sheets),
        ("NORMAL_DIR", &fibers.normals),
    ] {
        writeln!(
            xml,
            "<DataArray type=\"Float64\" Name=\"{name}\" NumberOfComponents=\"3\" format=\"ascii\">"
        )
        .map_err(|_| Error::Numerical("vtu formatting failed"))?;
        for v in vecs {
            writeln!(xml, "{} {} {}", v.x, v.y, v.z)
                .map_err(|_| Error::Numerical("vtu formatting failed"))?;
        }
        xml.push_str("</DataArray>\n");
    }

    xml.push_str("</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n");
    Ok(xml.into_bytes())
}

/// Export a simulation result `.vtu` frame (`result_NNN.vtu`) backed by its exact reference
/// [`TetrahedralMesh`] and [`TaggedBoundaryMap`].
///
/// Handles both reference cell order and `svMultiPhysics`'s `native_cell_order` (swapped
/// `[c[0], c[1]]` negative-determinant cells), as well as exact `Float64` or `Float32`-rounded
/// `vtkPoints` coordinates.
pub fn export_reference_vtu_frame_to_glb(
    ref_mesh: &TetrahedralMesh,
    boundary: &TaggedBoundaryMap,
    result_vtu_bytes: &[u8],
    limits: &Limits,
) -> Result<VtuFrameGlbExport> {
    limits.check_input(result_vtu_bytes)?;
    let vtu_limits = VtuLimits {
        input_bytes: limits.input_bytes,
        decoded_bytes: limits.decoded_bytes,
        vertices: limits.vertices,
        cells: limits.triangles,
        selected_arrays: 16,
    };
    let decoded = read_tetrahedral(
        result_vtu_bytes,
        &[PointArrayRequest {
            name: "Displacement",
            components: 3,
        }],
        vtu_limits,
        || false,
    )?;

    let positions = decoded.positions_source_units();
    if positions.len() != ref_mesh.vertices_m().len()
        || decoded.cells().len() != ref_mesh.cells().len()
    {
        return Err(Error::InvalidInput(
            "result VTU vertex or cell count does not match reference mesh",
        ));
    }

    if decoded.cells() != ref_mesh.cells()
        && decoded.cells() != native_cell_order(ref_mesh).as_slice()
    {
        return Err(Error::InvalidInput(
            "result VTU cell connectivity/order does not match reference mesh",
        ));
    }

    for (p, q) in positions.iter().zip(ref_mesh.vertices_m()) {
        let exact = *p == [q.x, q.y, q.z];
        let f32_rounded = *p
            == [
                f64::from(q.x as f32),
                f64::from(q.y as f32),
                f64::from(q.z as f32),
            ];
        if !exact && !f32_rounded {
            return Err(Error::InvalidInput(
                "result VTU coordinates do not match reference mesh (exact or Float32)",
            ));
        }
    }

    let disp = decoded.point_arrays()[0].values();
    let (deformed_vertices, maximum_displacement_m) =
        apply_displacement(ref_mesh.vertices_m(), disp)?;
    let time_value_s = validated_time(decoded.time_value_source_units())?;

    let (boundary_tris, boundary_tags) = extract_tagged_boundary(ref_mesh, Some(boundary))?;
    let tagged_surface =
        TaggedTriangleMesh::from_raw_parts(deformed_vertices, boundary_tris, boundary_tags)?;

    let extras = json!({
        "time_value_s": time_value_s,
        "maximum_displacement_m": maximum_displacement_m,
        "source": "vtu_reference_frame",
    });
    let glb_bytes = export_tagged_glb(&tagged_surface, None, Some(extras))?;
    let sha256 = sha256_prefixed(&glb_bytes);

    Ok(VtuFrameGlbExport {
        glb_bytes,
        sha256,
        time_value_s,
        maximum_displacement_m,
        coordinate_frame: "glTF 2.0 Y-up metres".to_string(),
        vertex_count: tagged_surface.vertices().len(),
        triangle_count: tagged_surface.triangles().len(),
    })
}

/// Export a standalone `.vtu` frame (with `Displacement` point array) to `.glb`.
///
/// Normalizes consistently negative-determinant cells (e.g. `svMultiPhysics` native cell order)
/// by swapping `[c[0], c[1]]` before admitting [`TetrahedralMesh`], while rejecting mixed-sign
/// or zero-determinant cells.
pub fn export_standalone_vtu_frame_to_glb(
    vtu_bytes: &[u8],
    boundary: Option<&TaggedBoundaryMap>,
    limits: &Limits,
) -> Result<VtuFrameGlbExport> {
    limits.check_input(vtu_bytes)?;
    let vtu_limits = VtuLimits {
        input_bytes: limits.input_bytes,
        decoded_bytes: limits.decoded_bytes,
        vertices: limits.vertices,
        cells: limits.triangles,
        selected_arrays: 16,
    };
    let decoded = read_tetrahedral(
        vtu_bytes,
        &[PointArrayRequest {
            name: "Displacement",
            components: 3,
        }],
        vtu_limits,
        || false,
    )?;

    let ref_points: Vec<Point3<f64>> = decoded
        .positions_source_units()
        .iter()
        .map(|p| {
            if p.iter().any(|v| !v.is_finite() || v.abs() > 1e6) {
                return Err(Error::InvalidInput(
                    "standalone VTU coordinates must be finite metres",
                ));
            }
            Ok(Point3::new(p[0], p[1], p[2]))
        })
        .collect::<Result<Vec<_>>>()?;

    let mut pos_count = 0usize;
    let mut neg_count = 0usize;
    for c in decoded.cells() {
        let p = c.map(|v| ref_points[v as usize]);
        let det = tet_determinant(p);
        if !det.is_finite() || det == 0.0 {
            return Err(Error::InvalidInput(
                "standalone VTU contains zero-determinant or non-finite cell",
            ));
        }
        if det > 0.0 {
            pos_count += 1;
        } else {
            neg_count += 1;
        }
    }
    if pos_count > 0 && neg_count > 0 {
        return Err(Error::InvalidInput(
            "standalone VTU contains mixed positive and negative determinant cells",
        ));
    }

    let mut normalized_cells = decoded.cells().to_vec();
    if neg_count > 0 {
        for c in &mut normalized_cells {
            c.swap(0, 1);
        }
    }

    let vol_limits = VolumeLimits {
        maximum_vertices: limits.vertices,
        maximum_cells: limits.triangles,
        maximum_face_records: limits.triangles.saturating_mul(4),
        ..VolumeLimits::default()
    };
    let ref_mesh = TetrahedralMesh::new(ref_points, normalized_cells, vol_limits, || false)?;

    let disp = decoded.point_arrays()[0].values();
    let (deformed_vertices, maximum_displacement_m) =
        apply_displacement(ref_mesh.vertices_m(), disp)?;
    let time_value_s = validated_time(decoded.time_value_source_units())?;

    let (boundary_tris, boundary_tags) = extract_tagged_boundary(&ref_mesh, boundary)?;
    let tagged_surface =
        TaggedTriangleMesh::from_raw_parts(deformed_vertices, boundary_tris, boundary_tags)?;

    let extras = if boundary.is_none() {
        json!({
            "time_value_s": time_value_s,
            "maximum_displacement_m": maximum_displacement_m,
            "source": "vtu_standalone_frame",
            "default_surface_label": "myocardium",
        })
    } else {
        json!({
            "time_value_s": time_value_s,
            "maximum_displacement_m": maximum_displacement_m,
            "source": "vtu_standalone_frame",
        })
    };
    let glb_bytes = export_tagged_glb(&tagged_surface, None, Some(extras))?;
    let sha256 = sha256_prefixed(&glb_bytes);

    Ok(VtuFrameGlbExport {
        glb_bytes,
        sha256,
        time_value_s,
        maximum_displacement_m,
        coordinate_frame: "glTF 2.0 Y-up metres".to_string(),
        vertex_count: tagged_surface.vertices().len(),
        triangle_count: tagged_surface.triangles().len(),
    })
}

/// Helper re-converting glTF Y-up points in an exported frame back to canonical Z-up
/// (convenient for verification callers).
#[allow(dead_code)]
fn _canonical_point(p: Point3<f64>) -> Point3<f64> {
    gltf_y_up_to_canonical(p)
}

#[inline]
fn sorted_tri(mut tri: [u32; 3]) -> [u32; 3] {
    tri.sort_unstable();
    tri
}

#[inline]
fn tet_determinant(p: [Point3<f64>; 4]) -> f64 {
    let e1 = p[1] - p[0];
    let e2 = p[2] - p[0];
    let e3 = p[3] - p[0];
    e1.dot(&e2.cross(&e3))
}

fn native_cell_order(mesh: &TetrahedralMesh) -> Vec<[u32; 4]> {
    mesh.cells()
        .iter()
        .map(|c| {
            let p = c.map(|v| mesh.vertices_m()[v as usize]);
            let mut result = *c;
            if tet_determinant(p) > 0.0 {
                result.swap(0, 1);
            }
            result
        })
        .collect()
}

fn apply_displacement(vertices_m: &[Point3<f64>], disp: &[f64]) -> Result<(Vec<Point3<f64>>, f64)> {
    if disp.len() != vertices_m.len() * 3 {
        return Err(Error::InvalidInput(
            "Displacement array length does not match mesh vertex count",
        ));
    }
    let mut deformed = Vec::with_capacity(vertices_m.len());
    let mut max_disp = 0.0_f64;
    for (p, u_slice) in vertices_m.iter().zip(disp.chunks_exact(3)) {
        if u_slice.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput(
                "displacement components must be finite",
            ));
        }
        let u = Vector3::new(u_slice[0], u_slice[1], u_slice[2]);
        let norm = u.norm();
        if !norm.is_finite() {
            return Err(Error::Numerical("displacement magnitude overflow"));
        }
        max_disp = max_disp.max(norm);
        let p_def = Point3::new(p.x + u.x, p.y + u.y, p.z + u.z);
        if p_def.coords.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("deformed coordinate overflow"));
        }
        deformed.push(p_def);
    }
    Ok((deformed, max_disp))
}

fn validated_time(time_opt: Option<f64>) -> Result<Option<f64>> {
    if let Some(t) = time_opt
        && !t.is_finite()
    {
        return Err(Error::InvalidInput("VTU TimeValue must be finite"));
    }
    Ok(time_opt)
}

type BoundaryTrisAndTags = (Vec<[u32; 3]>, Vec<Option<CardiacSurfaceTag>>);

fn extract_tagged_boundary(
    mesh: &TetrahedralMesh,
    boundary: Option<&TaggedBoundaryMap>,
) -> Result<BoundaryTrisAndTags> {
    let bfs = mesh.boundary_faces();
    let mut tris = Vec::with_capacity(bfs.len());
    let mut tags = Vec::with_capacity(bfs.len());
    if let Some(map) = boundary {
        if map.faces.len() != bfs.len() {
            return Err(Error::InvalidInput(
                "tagged boundary map face count does not match tetrahedral boundary",
            ));
        }
        let lookup = map.lookup_map()?;
        for bf in bfs {
            let tag = *lookup
                .get(&sorted_tri(bf.vertices()))
                .ok_or(Error::InvalidInput(
                    "tetrahedral boundary face missing from tagged boundary map",
                ))?;
            tris.push(bf.vertices());
            tags.push(Some(tag));
        }
    } else {
        for bf in bfs {
            tris.push(bf.vertices());
            tags.push(None);
        }
    }
    Ok((tris, tags))
}

fn sha256_prefixed(bytes: &[u8]) -> String {
    let digest = Sha256::digest(bytes);
    let mut hex = String::with_capacity(7 + 64);
    hex.push_str("sha256:");
    for byte in digest {
        let _ = write!(&mut hex, "{byte:02x}");
    }
    hex
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::heart_gltf::import_tagged_glb;
    use crate::vtu::read_tetrahedral_with_cell_arrays;
    use hemo_geom::fibers::{FiberConfig, generate_fibers};
    use hemo_geom::heart::validate_heart_model;

    fn make_single_prism_tet_mesh() -> (TetrahedralMesh, TaggedBoundaryMap) {
        // Closed thick prism (canonical Z-up metres, ~0.08 m extent)
        let vertices = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.06, 0.0, 0.0),
            Point3::new(0.0, 0.06, 0.0),
            Point3::new(0.0, 0.0, 0.08),
            Point3::new(0.06, 0.0, 0.08),
            Point3::new(0.0, 0.06, 0.08),
        ];
        // Split prism into 3 positive-determinant tetrahedra
        let mut cells = vec![[0, 1, 2, 5], [0, 1, 5, 4], [0, 4, 5, 3]];
        for c in &mut cells {
            let p = c.map(|i| vertices[i as usize]);
            if tet_determinant(p) < 0.0 {
                c.swap(0, 1);
            }
        }
        let mesh =
            TetrahedralMesh::new(vertices, cells, VolumeLimits::unbounded(), || false).unwrap();

        let tags: Vec<CardiacSurfaceTag> = mesh
            .boundary_faces()
            .iter()
            .map(|bf| {
                let pts = bf.vertices().map(|v| mesh.vertices_m()[v as usize]);
                let cz = (pts[0].z + pts[1].z + pts[2].z) / 3.0;
                if (cz - 0.08).abs() < 1e-9 {
                    CardiacSurfaceTag::Base
                } else if (cz - 0.0).abs() < 1e-9 {
                    CardiacSurfaceTag::LvEndo
                } else {
                    CardiacSurfaceTag::Epi
                }
            })
            .collect();
        let boundary = TaggedBoundaryMap::from_boundary_tags(&mesh, &tags).unwrap();
        (mesh, boundary)
    }

    fn make_result_vtu_bytes(
        mesh: &TetrahedralMesh,
        use_native_cell_order: bool,
        use_float32_points: bool,
        displacements: &[[f64; 3]],
        time_value: Option<f64>,
    ) -> Vec<u8> {
        let cells = if use_native_cell_order {
            native_cell_order(mesh)
        } else {
            mesh.cells().to_vec()
        };
        let point_type = if use_float32_points {
            "Float32"
        } else {
            "Float64"
        };
        let mut xml = String::new();
        writeln!(
            xml,
            "<?xml version=\"1.0\"?><VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid>"
        )
        .unwrap();
        if let Some(t) = time_value {
            writeln!(
                xml,
                "<FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">{t}</DataArray></FieldData>"
            )
            .unwrap();
        }
        writeln!(
            xml,
            "<Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\"><Points><DataArray type=\"{point_type}\" Name=\"Points\" NumberOfComponents=\"3\" format=\"ascii\">",
            mesh.vertices_m().len(),
            cells.len()
        )
        .unwrap();
        for p in mesh.vertices_m() {
            if use_float32_points {
                writeln!(xml, "{} {} {}", p.x as f32, p.y as f32, p.z as f32).unwrap();
            } else {
                writeln!(xml, "{} {} {}", p.x, p.y, p.z).unwrap();
            }
        }
        xml.push_str("</DataArray></Points><Cells><DataArray type=\"Int32\" Name=\"connectivity\" NumberOfComponents=\"1\" format=\"ascii\">");
        for c in &cells {
            writeln!(xml, "{} {} {} {}", c[0], c[1], c[2], c[3]).unwrap();
        }
        xml.push_str("</DataArray><DataArray type=\"Int32\" Name=\"offsets\" NumberOfComponents=\"1\" format=\"ascii\">");
        for i in 1..=cells.len() {
            writeln!(xml, "{}", 4 * i).unwrap();
        }
        xml.push_str("</DataArray><DataArray type=\"UInt8\" Name=\"types\" NumberOfComponents=\"1\" format=\"ascii\">");
        for _ in &cells {
            xml.push_str("10 ");
        }
        xml.push_str("</DataArray></Cells><PointData><DataArray type=\"Float64\" Name=\"Displacement\" NumberOfComponents=\"3\" format=\"ascii\">");
        for d in displacements {
            writeln!(xml, "{} {} {}", d[0], d[1], d[2]).unwrap();
        }
        xml.push_str("</DataArray></PointData></Piece></UnstructuredGrid></VTKFile>");
        xml.into_bytes()
    }

    #[test]
    fn write_vtu_with_fibers_round_trips_through_vtu_reader_and_vtkio() {
        let (mesh, boundary) = make_single_prism_tet_mesh();
        let fibers = generate_fibers(
            &mesh,
            &boundary.to_fibers_boundary(),
            &FiberConfig::default(),
        )
        .unwrap();

        let vtu_bytes = write_vtu_with_fibers(&mesh, &fibers).expect("write vtu with fibers");
        let decoded = read_tetrahedral_with_cell_arrays(
            &vtu_bytes,
            &[],
            &[
                PointArrayRequest {
                    name: "FIB_DIR",
                    components: 3,
                },
                PointArrayRequest {
                    name: "SHEET_DIR",
                    components: 3,
                },
                PointArrayRequest {
                    name: "NORMAL_DIR",
                    components: 3,
                },
            ],
            VtuLimits::default(),
            || false,
        )
        .expect("read back fiber cell arrays");

        assert_eq!(decoded.cells(), mesh.cells());
        for (idx, vecs) in [&fibers.fibers, &fibers.sheets, &fibers.normals]
            .into_iter()
            .enumerate()
        {
            let vals = decoded.cell_arrays()[idx].values();
            assert_eq!(vals.len(), mesh.cells().len() * 3);
            for (c, expected) in vecs.iter().enumerate() {
                let got = Vector3::new(vals[3 * c], vals[3 * c + 1], vals[3 * c + 2]);
                assert!((got - expected).norm() < 1e-12);
            }
        }

        // Independent vtkio verification
        let vtk = vtkio::Vtk::parse_legacy_be(vtu_bytes.as_slice())
            .or_else(|_| vtkio::model::Vtk::parse_xml(vtu_bytes.as_slice()))
            .expect("vtkio xml parse");
        assert!(matches!(
            vtk.data,
            vtkio::model::DataSet::UnstructuredGrid { .. }
        ));
    }

    #[test]
    fn reference_vtu_frame_with_native_cell_order_and_float32_points_exports_valid_glb() {
        let (mesh, boundary) = make_single_prism_tet_mesh();
        let displacements = vec![
            [0.001, -0.002, 0.003],
            [0.004, 0.001, -0.001],
            [-0.002, 0.005, 0.000],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
        ];
        let vtu_bytes = make_result_vtu_bytes(&mesh, true, true, &displacements, Some(0.25));

        let exported =
            export_reference_vtu_frame_to_glb(&mesh, &boundary, &vtu_bytes, &Limits::default())
                .expect("export reference native-order Float32 result.vtu to glb");

        assert!(exported.sha256.starts_with("sha256:"));
        assert_eq!(exported.time_value_s, Some(0.25));
        let expected_max = displacements
            .iter()
            .map(|d| d[0].hypot(d[1]).hypot(d[2]))
            .fold(0.0_f64, f64::max);
        assert!((exported.maximum_displacement_m - expected_max).abs() < 1e-12);
        assert!(
            exported
                .maximum_displacement()
                .get::<uom::si::length::meter>()
                > 0.0
        );
        assert_eq!(
            exported
                .time_value()
                .unwrap()
                .get::<uom::si::time::second>(),
            0.25
        );

        // Verify GLB parses cleanly with independent `gltf` crate + extras metadata
        let parsed = gltf::Gltf::from_slice(&exported.glb_bytes).expect("gltf parse");
        let extras_raw = parsed.document.as_json().extras.as_ref().unwrap().get();
        let extras: serde_json::Value = serde_json::from_str(extras_raw).unwrap();
        assert_eq!(extras["research_only"], true);
        assert_eq!(extras["clinical_validation"], false);
        assert_eq!(extras["coordinate_frame"], "glTF 2.0 Y-up metres");
        assert_eq!(extras["time_value_s"], 0.25);

        // Re-import via heart_gltf and verify deformed vertex positions match p + u
        let reimported =
            import_tagged_glb(&exported.glb_bytes, &Limits::default()).expect("reimport glb");
        assert_eq!(reimported.triangles().len(), mesh.boundary_faces().len());
        let report = validate_heart_model(&reimported);
        assert!(report.topology.watertight);
        assert!(report.topology.manifold);
        assert!(report.topology.outward_normals);
        assert_eq!(report.tags.untagged_faces, 0);

        // Confirm vertex 2 moved by (-0.002, 0.005, 0.0) from (0, 0.06, 0) -> (-0.002, 0.065, 0)
        let moved_target = Point3::new(-0.002, 0.065, 0.0);
        assert!(
            reimported
                .vertices()
                .iter()
                .any(|v| (v - moved_target).norm() < 1e-6),
            "expected deformed vertex at {moved_target:?}"
        );
    }

    #[test]
    fn standalone_vtu_frame_normalizes_negative_determinant_and_rejects_mixed_signs() {
        let (mesh, boundary) = make_single_prism_tet_mesh();
        let displacements = vec![[0.002, 0.0, 0.0]; mesh.vertices_m().len()];
        let native_vtu = make_result_vtu_bytes(&mesh, true, false, &displacements, Some(0.5));

        // Standalone with no boundary tags (falls back to untagged / myocardium)
        let exported = export_standalone_vtu_frame_to_glb(&native_vtu, None, &Limits::default())
            .expect("standalone negative-det VTU must normalize and export");
        assert_eq!(exported.time_value_s, Some(0.5));
        let reimported = import_tagged_glb(&exported.glb_bytes, &Limits::default()).unwrap();
        assert_eq!(reimported.triangles().len(), mesh.boundary_faces().len());

        // Standalone with explicit boundary map preserves tags
        let exported_tagged =
            export_standalone_vtu_frame_to_glb(&native_vtu, Some(&boundary), &Limits::default())
                .unwrap();
        let reimported_tagged =
            import_tagged_glb(&exported_tagged.glb_bytes, &Limits::default()).unwrap();
        let report = validate_heart_model(&reimported_tagged);
        assert_eq!(report.tags.untagged_faces, 0);

        // Mixed-sign determinants must be rejected!
        let mut mixed_cells = mesh.cells().to_vec();
        mixed_cells[0].swap(0, 1); // cell 0 negative, cells 1 & 2 positive
        let mixed_vtu = format!(
            "<?xml version=\"1.0\"?><VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\"><Points><DataArray type=\"Float64\" Name=\"Points\" NumberOfComponents=\"3\" format=\"ascii\">{}</DataArray></Points><Cells><DataArray type=\"Int32\" Name=\"connectivity\" NumberOfComponents=\"1\" format=\"ascii\">{}</DataArray><DataArray type=\"Int32\" Name=\"offsets\" NumberOfComponents=\"1\" format=\"ascii\">4 8 12</DataArray><DataArray type=\"UInt8\" Name=\"types\" NumberOfComponents=\"1\" format=\"ascii\">10 10 10</DataArray></Cells><PointData><DataArray type=\"Float64\" Name=\"Displacement\" NumberOfComponents=\"3\" format=\"ascii\">{}</DataArray></PointData></Piece></UnstructuredGrid></VTKFile>",
            mesh.vertices_m().len(),
            mixed_cells.len(),
            mesh.vertices_m()
                .iter()
                .map(|p| format!("{} {} {}", p.x, p.y, p.z))
                .collect::<Vec<_>>()
                .join(" "),
            mixed_cells
                .iter()
                .map(|c| format!("{} {} {} {}", c[0], c[1], c[2], c[3]))
                .collect::<Vec<_>>()
                .join(" "),
            displacements
                .iter()
                .map(|d| format!("{} {} {}", d[0], d[1], d[2]))
                .collect::<Vec<_>>()
                .join(" "),
        );
        let err =
            export_standalone_vtu_frame_to_glb(mixed_vtu.as_bytes(), None, &Limits::default())
                .expect_err("mixed-sign determinant VTU must be rejected");
        assert!(matches!(err, Error::InvalidInput(_)));
    }
}
