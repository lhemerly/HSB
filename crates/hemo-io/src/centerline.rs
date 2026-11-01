//! Bounded VTK PolyData line import. Coordinates retain caller-interpreted units.
//! This decodes paths, not anatomical labels, branches, radii or medical metadata.
use crate::{
    Limits,
    util::{integer, malformed, product},
    vtk_xml::{Arrays, child, index, integer_type, named_array, split_appended},
};
use hemo_core::{Error, Result};

/// Input point coordinates and ordered line connectivity, as stored in the file.
pub struct VtpLines {
    pub points: Vec<[f64; 3]>,
    pub lines: Vec<Vec<usize>>,
}

/// Decode a single-piece, line-only VTK PolyData file without resolving files or URLs.
/// The caller must establish coordinate units, frame and the intended line.
pub fn parse_vtp_lines(bytes: &[u8], limits: Limits) -> Result<VtpLines> {
    limits.check_input(bytes)?;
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
    if root.tag_name().name() != "VTKFile" || root.attribute("type") != Some("PolyData") {
        return Err(Error::Unsupported("centerline must be serial VTK PolyData"));
    }
    let arrays = Arrays::new(root, appended, limits.decoded_bytes)?;
    let piece = child(child(root, "PolyData")?, "Piece")?;
    let count = integer(piece.attribute("NumberOfPoints").ok_or_else(malformed)?)?;
    let line_count = integer(piece.attribute("NumberOfLines").ok_or_else(malformed)?)?;
    if count < 2 || count > limits.vertices.min(5_000_000) || line_count == 0 || line_count > 10_000
    {
        return Err(Error::ResourceLimit("VTK centerline point or line count"));
    }
    for attribute in ["NumberOfVerts", "NumberOfPolys", "NumberOfStrips"] {
        if integer(piece.attribute(attribute).unwrap_or("0"))? != 0 {
            return Err(Error::Unsupported(
                "centerline PolyData must contain only lines",
            ));
        }
    }
    let points_node = child(piece, "Points")?;
    let data: Vec<_> = points_node
        .children()
        .filter(|n| n.has_tag_name("DataArray"))
        .collect();
    if data.len() != 1
        || data[0].attribute("NumberOfComponents") != Some("3")
        || !matches!(data[0].attribute("type"), Some("Float32" | "Float64"))
    {
        return Err(malformed());
    }
    let values = arrays.read(data[0], product(count, 3, limits.decoded_bytes / 8)?)?;
    if values.len() != count * 3 {
        return Err(malformed());
    }
    let points = values.chunks_exact(3).map(|p| [p[0], p[1], p[2]]).collect();
    let lines_node = child(piece, "Lines")?;
    let connectivity = named_array(lines_node, "connectivity")?;
    let offsets = named_array(lines_node, "offsets")?;
    if !connectivity.attribute("type").is_some_and(integer_type)
        || !offsets.attribute("type").is_some_and(integer_type)
    {
        return Err(malformed());
    }
    let ends = arrays.read(offsets, line_count)?;
    if ends.len() != line_count {
        return Err(malformed());
    }
    let indices = arrays.read(connectivity, (limits.decoded_bytes / 8).min(5_000_000))?;
    let mut lines = Vec::with_capacity(line_count);
    let mut start = 0;
    for end in ends {
        let end = index(end, indices.len())?;
        if end < start || end - start < 2 {
            return Err(malformed());
        }
        let line = indices[start..end]
            .iter()
            .map(|&v| index(v, count - 1))
            .collect::<Result<Vec<_>>>()?;
        lines.push(line);
        start = end;
    }
    if start != indices.len() {
        return Err(malformed());
    }
    Ok(VtpLines { points, lines })
}
