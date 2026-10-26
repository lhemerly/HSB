use crate::{
    mesh::MeshBuilder,
    util::{Endian, base64_decode, finite, inflate, integer, malformed, product, slice},
};
use hemo_core::{Error, Result};
use hemo_geom::Point3;
use roxmltree::Node;
use std::{borrow::Cow, cell::Cell};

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
    let endian = match root.attribute("byte_order").unwrap_or("LittleEndian") {
        "LittleEndian" => Endian::Little,
        "BigEndian" => Endian::Big,
        _ => return Err(malformed()),
    };
    let header_bytes = match root.attribute("header_type").unwrap_or("UInt32") {
        "UInt32" => 4,
        "UInt64" => 8,
        _ => return Err(Error::Unsupported("VTK header type")),
    };
    let compressed = match root.attribute("compressor") {
        None | Some("") => false,
        Some("vtkZLibDataCompressor") => true,
        _ => return Err(Error::Unsupported("VTK compression codec")),
    };
    if root
        .descendants()
        .any(|node| node.attribute("Source").is_some())
    {
        return Err(Error::Unsupported("external VTK piece"));
    }
    let appnodes: Vec<_> = root
        .children()
        .filter(|n| n.has_tag_name("AppendedData"))
        .collect();
    if appnodes.len() > 1 {
        return Err(malformed());
    }
    let app_encoding = appnodes
        .first()
        .and_then(|n| n.attribute("encoding"))
        .unwrap_or("base64");
    if !matches!(app_encoding, "base64" | "raw") {
        return Err(Error::Unsupported("VTK appended encoding"));
    }
    let mut offsets: Vec<_> = root
        .descendants()
        .filter(|n| n.has_tag_name("DataArray") && n.attribute("format") == Some("appended"))
        .map(|n| integer(n.attribute("offset").ok_or_else(malformed)?))
        .collect::<Result<_>>()?;
    offsets.sort_unstable();
    offsets.dedup();
    let arrays = Arrays {
        endian,
        header_bytes,
        compressed,
        appended,
        app_encoding,
        offsets,
        remaining: Cell::new(output.options.limits.decoded_bytes),
    };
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

fn index(v: f64, maximum: usize) -> Result<usize> {
    if v < 0.0 || v.fract() != 0.0 || v > maximum as f64 {
        Err(malformed())
    } else {
        Ok(v as usize)
    }
}
fn child<'a, 'b>(node: Node<'a, 'b>, name: &str) -> Result<Node<'a, 'b>> {
    let mut found = node.children().filter(|n| n.has_tag_name(name));
    let item = found.next().ok_or_else(malformed)?;
    if found.next().is_some() {
        return Err(malformed());
    }
    Ok(item)
}
fn named_array<'a, 'b>(node: Node<'a, 'b>, name: &str) -> Result<Node<'a, 'b>> {
    let mut found = node
        .children()
        .filter(|n| n.has_tag_name("DataArray") && n.attribute("Name") == Some(name));
    let item = found.next().ok_or_else(malformed)?;
    if found.next().is_some()
        || item
            .attribute("NumberOfComponents")
            .is_some_and(|n| n != "1")
    {
        return Err(malformed());
    }
    Ok(item)
}

type XmlSections<'a> = (Cow<'a, [u8]>, Option<&'a [u8]>);
fn split_appended(bytes: &[u8]) -> Result<XmlSections<'_>> {
    let Some(start) = bytes
        .windows(b"<AppendedData".len())
        .position(|w| w == b"<AppendedData")
    else {
        return Ok((Cow::Borrowed(bytes), None));
    };
    let open_end = start
        + bytes[start..]
            .iter()
            .position(|&b| b == b'>')
            .ok_or_else(malformed)?
        + 1;
    let underscore = open_end
        + bytes[open_end..]
            .iter()
            .position(|b| !b.is_ascii_whitespace())
            .ok_or_else(malformed)?;
    if bytes[underscore] != b'_' {
        return Err(malformed());
    }
    let close = bytes
        .windows(b"</AppendedData>".len())
        .rposition(|w| w == b"</AppendedData>")
        .ok_or_else(malformed)?;
    if close <= underscore {
        return Err(malformed());
    }
    let mut xml = bytes[..underscore + 1].to_vec();
    xml.extend_from_slice(&bytes[close..]);
    Ok((Cow::Owned(xml), Some(&bytes[underscore + 1..close])))
}

struct Arrays<'a> {
    endian: Endian,
    header_bytes: usize,
    compressed: bool,
    appended: Option<&'a [u8]>,
    app_encoding: &'a str,
    offsets: Vec<usize>,
    remaining: Cell<usize>,
}
impl Arrays<'_> {
    fn read(&self, node: Node<'_, '_>, maximum: usize) -> Result<Vec<f64>> {
        let kind = node.attribute("type").ok_or_else(malformed)?;
        let width = match kind {
            "Int8" | "UInt8" => 1,
            "Int16" | "UInt16" => 2,
            "Int32" | "UInt32" | "Float32" => 4,
            "Int64" | "UInt64" | "Float64" => 8,
            _ => return Err(Error::Unsupported("VTK numeric type")),
        };
        let maximum = maximum.min(self.remaining.get() / 8);
        let data: Cow<'_, [u8]> = match node.attribute("format").unwrap_or("ascii") {
            "ascii" => {
                let mut values = Vec::new();
                for text in node.children().filter_map(|n| n.text()) {
                    for token in text.split_whitespace() {
                        if values.len() >= maximum {
                            return Err(Error::ResourceLimit("VTK array size"));
                        }
                        let value = ascii_scalar(token, kind)?;
                        values.push(value);
                    }
                }
                self.remaining.set(self.remaining.get() - values.len() * 8);
                return Ok(values);
            }
            "binary" => {
                let text: String = node.children().filter_map(|n| n.text()).collect();
                Cow::Owned(base64_decode(text.as_bytes(), self.remaining.get())?)
            }
            "appended" => {
                let offset = integer(node.attribute("offset").ok_or_else(malformed)?)?;
                let data = self.appended.ok_or_else(malformed)?;
                let end = self
                    .offsets
                    .iter()
                    .copied()
                    .find(|&next| next > offset)
                    .unwrap_or(data.len());
                let part = data.get(offset..end).ok_or_else(malformed)?;
                if self.app_encoding == "base64" {
                    Cow::Owned(base64_decode(part, self.remaining.get())?)
                } else {
                    Cow::Borrowed(part)
                }
            }
            _ => return Err(Error::Unsupported("VTK array encoding")),
        };
        let payload = self.unpack(&data, maximum.saturating_mul(width))?;
        if payload.len() % width != 0 {
            return Err(malformed());
        }
        let values = payload
            .chunks_exact(width)
            .map(|b| {
                finite(match kind {
                    "Int8" => b[0] as i8 as f64,
                    "UInt8" => b[0] as f64,
                    "Int16" => self.endian.u16(b)? as i16 as f64,
                    "UInt16" => self.endian.u16(b)? as f64,
                    "Int32" => self.endian.u32(b)? as i32 as f64,
                    "UInt32" => self.endian.u32(b)? as f64,
                    "Int64" => self.endian.u64(b)? as i64 as f64,
                    "UInt64" => self.endian.u64(b)? as f64,
                    "Float32" => f32::from_bits(self.endian.u32(b)?) as f64,
                    "Float64" => f64::from_bits(self.endian.u64(b)?),
                    _ => return Err(malformed()),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        self.remaining.set(self.remaining.get() - values.len() * 8);
        Ok(values)
    }
    fn header(&self, data: &[u8], index: usize) -> Result<usize> {
        let b = slice(
            data,
            index.checked_mul(self.header_bytes).ok_or_else(malformed)?,
            self.header_bytes,
        )?;
        usize::try_from(if self.header_bytes == 4 {
            self.endian.u32(b)? as u64
        } else {
            self.endian.u64(b)?
        })
        .map_err(|_| malformed())
    }
    fn unpack(&self, data: &[u8], maximum: usize) -> Result<Vec<u8>> {
        if !self.compressed {
            let length = self.header(data, 0)?;
            if length > maximum {
                return Err(Error::ResourceLimit("VTK decoded array size"));
            }
            let payload = slice(data, self.header_bytes, length)?;
            if data[self.header_bytes + length..]
                .iter()
                .any(|b| !b.is_ascii_whitespace())
            {
                return Err(malformed());
            }
            return Ok(payload.to_vec());
        }
        let blocks = self.header(data, 0)?;
        let size = self.header(data, 1)?;
        let last = self.header(data, 2)?;
        if blocks > 1_000_000 || last > size || (blocks > 0 && size == 0) {
            return Err(malformed());
        }
        let final_size = if last == 0 { size } else { last };
        let total = if blocks == 0 {
            0
        } else {
            product(blocks - 1, size, maximum)?
                .checked_add(final_size)
                .ok_or(Error::ResourceLimit("VTK inflated size"))?
        };
        if total > maximum {
            return Err(Error::ResourceLimit("VTK inflated size"));
        }
        let mut offset = product(blocks + 3, self.header_bytes, data.len())?;
        let mut output = Vec::new();
        for i in 0..blocks {
            let compressed_size = self.header(data, i + 3)?;
            let block = slice(data, offset, compressed_size)?;
            output.extend_from_slice(&inflate(
                block,
                if i + 1 == blocks { final_size } else { size },
            )?);
            offset += compressed_size;
        }
        if data[offset..].iter().any(|b| !b.is_ascii_whitespace()) {
            return Err(malformed());
        }
        Ok(output)
    }
}
fn integer_type(kind: &str) -> bool {
    matches!(
        kind,
        "Int8" | "UInt8" | "Int16" | "UInt16" | "Int32" | "UInt32" | "Int64" | "UInt64"
    )
}

fn ascii_scalar(token: &str, kind: &str) -> Result<f64> {
    macro_rules! parse {
        ($t:ty) => {
            token
                .parse::<$t>()
                .map(|v| v as f64)
                .map_err(|_| malformed())?
        };
    }
    finite(match kind {
        "Int8" => parse!(i8),
        "UInt8" => parse!(u8),
        "Int16" => parse!(i16),
        "UInt16" => parse!(u16),
        "Int32" => parse!(i32),
        "UInt32" => parse!(u32),
        "Int64" => parse!(i64),
        "UInt64" => parse!(u64),
        "Float32" => parse!(f32),
        "Float64" => parse!(f64),
        _ => return Err(malformed()),
    })
}
