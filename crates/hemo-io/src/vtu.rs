//! Bounded serial linear-volume VTU decoding with separate tetrahedron/H8 entrypoints.
//! Coordinates and selected values retain source units. No units, timestamps,
//! anatomical labels or pressure reference are inferred from names or ranges.
use crate::{
    util::{integer, malformed, product},
    vtk_xml::{Arrays, child, index, integer_type, named_array, split_appended},
};
use hemo_core::{Error, Result};
use hemo_geom::{
    Point3,
    volume::{TetrahedralMesh, VolumeLimits},
};
use zeroize::Zeroize;

#[derive(Debug, Clone, Copy)]
pub struct VtuLimits {
    pub input_bytes: usize,
    /// Cumulative decoded f64 scalar storage, including topology arrays.
    /// Input, XML, decompression buffers and mesh admission use additional memory.
    pub decoded_bytes: usize,
    pub vertices: usize,
    pub cells: usize,
    pub selected_arrays: usize,
}
impl Default for VtuLimits {
    fn default() -> Self {
        Self {
            input_bytes: 500_000_000,
            decoded_bytes: 500_000_000,
            vertices: 250_000,
            cells: 1_500_000,
            selected_arrays: 256,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct PointArrayRequest<'a> {
    pub name: &'a str,
    pub components: usize,
}

#[derive(Debug)]
pub struct PointArray {
    name: String,
    components: usize,
    values: Vec<f64>,
}
impl PointArray {
    pub fn name(&self) -> &str {
        &self.name
    }
    pub fn components(&self) -> usize {
        self.components
    }
    /// Interleaved components in unchanged source point/cell order and units.
    pub fn values(&self) -> &[f64] {
        &self.values
    }
}
impl Drop for PointArray {
    fn drop(&mut self) {
        self.values.zeroize();
    }
}

#[derive(Debug)]
pub struct LinearVolumeSource<const N: usize> {
    positions: Vec<[f64; 3]>,
    cells: Vec<[u32; N]>,
    arrays: Vec<PointArray>,
    cell_arrays: Vec<PointArray>,
    time_value: Option<f64>,
}
pub type TetrahedralSource = LinearVolumeSource<4>;
/// Decoded H8 topology and fields; this is not geometric or mechanical admission.
pub type HexahedralSource = LinearVolumeSource<8>;
impl<const N: usize> LinearVolumeSource<N> {
    pub fn positions_source_units(&self) -> &[[f64; 3]] {
        &self.positions
    }
    pub fn cells(&self) -> &[[u32; N]] {
        &self.cells
    }
    pub fn point_arrays(&self) -> &[PointArray] {
        &self.arrays
    }
    /// Cell attributes retain the exact source cell order; no interpolation.
    pub fn cell_arrays(&self) -> &[PointArray] {
        &self.cell_arrays
    }
    /// Optional dataset TimeValue, in unchanged source units.
    pub fn time_value_source_units(&self) -> Option<f64> {
        self.time_value
    }
}

impl TetrahedralSource {
    /// The caller declares the coordinate unit conversion. This does not certify
    /// its provenance or convert field values. Full geometric/topological mesh
    /// admission occurs here, preserving point and cell order.
    pub fn into_si(
        self,
        metres_per_source_unit: f64,
        limits: VolumeLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<ImportedVolume> {
        self.into_si_impl(metres_per_source_unit, limits, cancelled, true)
    }

    /// Explicit solid-only face-complex admission. Unlike `into_si`, this does
    /// not require a manifold boundary. The caller must check mechanical
    /// constraints per face-connected body; this is not fluid/anatomy admission.
    pub fn into_si_solid_face_complex(
        self,
        metres_per_source_unit: f64,
        limits: VolumeLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<ImportedVolume> {
        self.into_si_impl(metres_per_source_unit, limits, cancelled, false)
    }

    fn into_si_impl(
        mut self,
        metres_per_source_unit: f64,
        limits: VolumeLimits,
        cancelled: impl Fn() -> bool,
        require_manifold: bool,
    ) -> Result<ImportedVolume> {
        if !metres_per_source_unit.is_finite() || metres_per_source_unit <= 0.0 {
            return Err(Error::InvalidInput(
                "positive finite source-to-metre scale required",
            ));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let vertices = self
            .positions
            .iter()
            .map(|p| {
                Point3::new(
                    p[0] * metres_per_source_unit,
                    p[1] * metres_per_source_unit,
                    p[2] * metres_per_source_unit,
                )
            })
            .collect();
        let cells = std::mem::take(&mut self.cells);
        let mesh = if require_manifold {
            TetrahedralMesh::new(vertices, cells, limits, cancelled)?
        } else {
            TetrahedralMesh::new_solid_face_complex(vertices, cells, limits, cancelled)?
        };
        Ok(ImportedVolume {
            mesh,
            arrays: std::mem::take(&mut self.arrays),
            cell_arrays: std::mem::take(&mut self.cell_arrays),
        })
    }
}
impl<const N: usize> Drop for LinearVolumeSource<N> {
    fn drop(&mut self) {
        self.positions.zeroize();
        self.cells.zeroize();
    }
}

#[derive(Debug)]
pub struct ImportedVolume {
    pub mesh: TetrahedralMesh,
    arrays: Vec<PointArray>,
    cell_arrays: Vec<PointArray>,
}
impl ImportedVolume {
    /// Fields still have source units, with exactly the mesh's point order.
    pub fn point_arrays(&self) -> &[PointArray] {
        &self.arrays
    }
    /// Values are unchanged by coordinate scaling and retain source cell order.
    pub fn cell_arrays(&self) -> &[PointArray] {
        &self.cell_arrays
    }
}

/// Decode one self-contained piece containing only VTK_TETRA (type 10).
/// Unrequested attributes are not decoded or certified. No source code, path,
/// external piece or URL is executed/resolved. Integer values beyond the exact
/// f64 integer range are rejected by the shared decoder.
pub fn read_tetrahedral(
    bytes: &[u8],
    requested: &[PointArrayRequest<'_>],
    limits: VtuLimits,
    cancelled: impl Fn() -> bool,
) -> Result<TetrahedralSource> {
    read_linear_volume::<4>(bytes, requested, &[], limits, cancelled, 10)
}

/// Decode explicitly requested point and cell attributes of a tetrahedral VTU.
/// Attribute associations and row order are preserved. Unrequested arrays are
/// not decoded or certified; geometric admission is still separate.
pub fn read_tetrahedral_with_cell_arrays(
    bytes: &[u8],
    points: &[PointArrayRequest<'_>],
    cells: &[PointArrayRequest<'_>],
    limits: VtuLimits,
    cancelled: impl Fn() -> bool,
) -> Result<TetrahedralSource> {
    read_linear_volume::<4>(bytes, points, cells, limits, cancelled, 10)
}

/// Decode only linear VTK_HEXAHEDRON (type 12), preserving native ordering.
/// Optional dataset TimeValue is decoded without inferring its units. Geometry,
/// Jacobians, surfaces and suitability for simulation require a separate audit.
/// The tetrahedral API continues to reject H8 and mixed-cell inputs.
pub fn read_hexahedral(
    bytes: &[u8],
    requested: &[PointArrayRequest<'_>],
    limits: VtuLimits,
    cancelled: impl Fn() -> bool,
) -> Result<HexahedralSource> {
    read_linear_volume::<8>(bytes, requested, &[], limits, cancelled, 12)
}

fn read_linear_volume<const N: usize>(
    bytes: &[u8],
    requested: &[PointArrayRequest<'_>],
    requested_cells: &[PointArrayRequest<'_>],
    limits: VtuLimits,
    cancelled: impl Fn() -> bool,
    cell_type: u8,
) -> Result<LinearVolumeSource<N>> {
    let check = || {
        if cancelled() {
            Err(Error::Cancelled)
        } else {
            Ok(())
        }
    };
    check()?;
    if bytes.is_empty() {
        return Err(malformed());
    }
    if bytes.len() > limits.input_bytes
        || requested.len().saturating_add(requested_cells.len()) > limits.selected_arrays
    {
        return Err(Error::ResourceLimit("VTU input or field selection"));
    }
    for selection in [requested, requested_cells] {
        for (i, r) in selection.iter().enumerate() {
            if r.name.is_empty()
                || r.name.len() > 256
                || !(1..=16).contains(&r.components)
                || selection[..i].iter().any(|old| old.name == r.name)
            {
                return Err(Error::InvalidInput("VTU field selection"));
            }
        }
    }
    let (xml, appended) = split_appended(bytes)?;
    let text = std::str::from_utf8(&xml).map_err(|_| malformed())?;
    let doc = roxmltree::Document::parse_with_options(
        text,
        roxmltree::ParsingOptions {
            allow_dtd: false,
            nodes_limit: 1_000_000,
            ..Default::default()
        },
    )
    .map_err(|_| malformed())?;
    let root = doc.root_element();
    if !root.has_tag_name("VTKFile") || root.attribute("type") != Some("UnstructuredGrid") {
        return Err(Error::Unsupported(
            "VTK dataset must be serial UnstructuredGrid",
        ));
    }
    let arrays = Arrays::new(root, appended, limits.decoded_bytes)?;
    let piece = child(child(root, "UnstructuredGrid")?, "Piece")?;
    let n = integer(piece.attribute("NumberOfPoints").ok_or_else(malformed)?)?;
    let c = integer(piece.attribute("NumberOfCells").ok_or_else(malformed)?)?;
    if n > limits.vertices || n > u32::MAX as usize || c > limits.cells || c > u32::MAX as usize {
        return Err(Error::ResourceLimit("VTU point or cell count"));
    }
    if n < N || c == 0 {
        return Err(malformed());
    }
    let node = child(child(piece, "Points")?, "DataArray")?;
    if node.attribute("NumberOfComponents") != Some("3")
        || !matches!(node.attribute("type"), Some("Float32" | "Float64"))
    {
        return Err(malformed());
    }
    let count = product(n, 3, limits.decoded_bytes / 8)?;
    let p = arrays.read(node, count)?;
    if p.len() != count {
        return Err(malformed());
    }
    let positions = p.as_chunks::<3>().0.to_vec();
    drop(p);
    check()?;
    let cell_node = child(piece, "Cells")?;
    let read_indices = |name, count| -> Result<Vec<f64>> {
        let node = named_array(cell_node, name)?;
        if !node.attribute("type").is_some_and(integer_type) {
            return Err(malformed());
        }
        let result = arrays.read(node, count)?;
        if result.len() != count {
            return Err(malformed());
        }
        Ok(result)
    };
    let types = read_indices("types", c)?;
    if types.iter().any(|&t| t != f64::from(cell_type)) {
        return Err(Error::Unsupported(if cell_type == 10 {
            "VTU cells must all be linear tetrahedra"
        } else {
            "VTU cells must all be linear hexahedra"
        }));
    }
    drop(types);
    let ends = read_indices("offsets", c)?;
    let count = product(c, N, limits.decoded_bytes / 8)?;
    if ends
        .iter()
        .enumerate()
        .any(|(i, &end)| end != (N * (i + 1)) as f64)
    {
        return Err(malformed());
    }
    drop(ends);
    check()?;
    let connectivity = read_indices("connectivity", count)?;
    let mut cells = Vec::with_capacity(c);
    for ids in connectivity.as_chunks::<N>().0 {
        let mut cell = [0; N];
        for (i, &id) in ids.iter().enumerate() {
            cell[i] = index(id, n - 1)? as u32;
        }
        let mut sorted = cell;
        sorted.sort_unstable();
        if sorted.windows(2).any(|w| w[0] == w[1]) {
            return Err(malformed());
        }
        cells.push(cell);
    }
    drop(connectivity);
    let select = |section: &str,
                  tuples: usize,
                  selection: &[PointArrayRequest<'_>]|
     -> Result<Vec<PointArray>> {
        let mut selected = Vec::with_capacity(selection.len());
        if !selection.is_empty() {
            let data = child(piece, section)?;
            for r in selection {
                check()?;
                let mut found = data.children().filter(|node| {
                    node.has_tag_name("DataArray") && node.attribute("Name") == Some(r.name)
                });
                let node = found.next().ok_or_else(malformed)?;
                if found.next().is_some()
                    || integer(node.attribute("NumberOfComponents").unwrap_or("1"))? != r.components
                {
                    return Err(malformed());
                }
                let count = product(tuples, r.components, limits.decoded_bytes / 8)?;
                let values = arrays.read(node, count)?;
                if values.len() != count {
                    return Err(malformed());
                }
                selected.push(PointArray {
                    name: r.name.to_owned(),
                    components: r.components,
                    values,
                });
            }
        }
        Ok(selected)
    };
    let selected = select("PointData", n, requested)?;
    let cell_arrays = select("CellData", c, requested_cells)?;
    check()?;
    let time_value = if child(root, "UnstructuredGrid")?
        .children()
        .any(|n| n.has_tag_name("FieldData"))
    {
        let field = child(child(root, "UnstructuredGrid")?, "FieldData")?;
        if field
            .children()
            .any(|n| n.attribute("Name") == Some("TimeValue"))
        {
            let node = named_array(field, "TimeValue")?;
            if !matches!(node.attribute("type"), Some("Float32" | "Float64"))
                || node.attribute("NumberOfTuples").is_some_and(|v| v != "1")
            {
                return Err(malformed());
            }
            let time = arrays.read(node, 1)?;
            if time.len() != 1 {
                return Err(malformed());
            }
            Some(time[0])
        } else {
            None
        }
    } else {
        None
    };
    Ok(LinearVolumeSource {
        positions,
        cells,
        arrays: selected,
        cell_arrays,
        time_value,
    })
}
