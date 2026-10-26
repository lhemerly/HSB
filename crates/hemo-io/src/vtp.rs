use crate::{
    mesh::MeshBuilder,
    util::{integer, malformed, product},
    vtk_xml::{Arrays, child, index, integer_type, named_array, split_appended},
};
use hemo_core::{Error, Result};
use hemo_geom::Point3;

pub(crate) fn parse(bytes: &[u8], output: &mut MeshBuilder) -> Result<()> {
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
        return Err(Error::Unsupported("VTK dataset must be serial PolyData"));
    }
    let arrays = Arrays::new(root, appended, output.options.limits.decoded_bytes)?;
    let polydata = child(root, "PolyData")?;
    for piece in polydata.children().filter(|n| n.has_tag_name("Piece")) {
        let count = integer(piece.attribute("NumberOfPoints").ok_or_else(malformed)?)?;
        output.check_vertices(count)?;
        for unsupported in ["NumberOfVerts", "NumberOfLines"] {
            if integer(piece.attribute(unsupported).unwrap_or("0"))? != 0 {
                return Err(Error::Unsupported("non-surface VTK cells"));
            }
        }
        let points = child(piece, "Points")?;
        let data: Vec<_> = points
            .children()
            .filter(|n| n.has_tag_name("DataArray"))
            .collect();
        if data.len() != 1 || data[0].attribute("NumberOfComponents") != Some("3") {
            return Err(malformed());
        }
        let values = arrays.read(
            data[0],
            product(count, 3, output.options.limits.decoded_bytes / 8)?,
        )?;
        if values.len() != count * 3 {
            return Err(malformed());
        }
        let base = output.vertices.len() as u32;
        for p in values.as_chunks::<3>().0.iter() {
            output.vertex(Point3::new(p[0], p[1], p[2]))?;
        }
        for (tag, attr, strip) in [
            ("Polys", "NumberOfPolys", false),
            ("Strips", "NumberOfStrips", true),
        ] {
            let cells = integer(piece.attribute(attr).unwrap_or("0"))?;
            if cells > output.options.limits.triangles {
                return Err(Error::ResourceLimit("VTK cell count"));
            }
            let Some(element) = piece.children().find(|n| n.has_tag_name(tag)) else {
                if cells != 0 {
                    return Err(malformed());
                }
                continue;
            };
            if cells == 0 && !element.children().any(|n| n.has_tag_name("DataArray")) {
                continue;
            }
            let connectivity_node = named_array(element, "connectivity")?;
            let offsets_node = named_array(element, "offsets")?;
            if !connectivity_node
                .attribute("type")
                .is_some_and(integer_type)
                || !offsets_node.attribute("type").is_some_and(integer_type)
            {
                return Err(malformed());
            }
            let ends = arrays.read(offsets_node, cells)?;
            if ends.len() != cells {
                return Err(malformed());
            }
            let connectivity =
                arrays.read(connectivity_node, output.options.limits.decoded_bytes / 8)?;
            let mut start = 0;
            for end in ends {
                let end = index(end, connectivity.len())?;
                if end < start {
                    return Err(malformed());
                }
                let indices = connectivity[start..end]
                    .iter()
                    .map(|&i| {
                        let i = index(i, count.saturating_sub(1))?;
                        base.checked_add(i as u32).ok_or_else(malformed)
                    })
                    .collect::<Result<Vec<_>>>()?;
                if strip {
                    if indices.len() < 3 {
                        return Err(malformed());
                    }
                    for (i, f) in indices.windows(3).enumerate() {
                        output.triangle(if i % 2 == 0 {
                            [f[0], f[1], f[2]]
                        } else {
                            [f[1], f[0], f[2]]
                        })?;
                    }
                } else {
                    output.polygon(&indices)?;
                }
                start = end;
            }
            if start != connectivity.len() {
                return Err(malformed());
            }
        }
    }
    Ok(())
}
