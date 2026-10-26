//! Shared bounded VTK XML numeric codec. No file or URL resolution.
use crate::util::{Endian, base64_decode, finite, inflate, integer, malformed, product, slice};
use hemo_core::{Error, Result};
use roxmltree::Node;
use std::{borrow::Cow, cell::Cell};

pub(crate) fn index(v: f64, maximum: usize) -> Result<usize> {
    if v < 0.0 || v.fract() != 0.0 || v > maximum as f64 {
        Err(malformed())
    } else {
        Ok(v as usize)
    }
}
pub(crate) fn child<'a, 'b>(node: Node<'a, 'b>, name: &str) -> Result<Node<'a, 'b>> {
    let mut found = node.children().filter(|n| n.has_tag_name(name));
    let item = found.next().ok_or_else(malformed)?;
    if found.next().is_some() {
        return Err(malformed());
    }
    Ok(item)
}
pub(crate) fn named_array<'a, 'b>(node: Node<'a, 'b>, name: &str) -> Result<Node<'a, 'b>> {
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
pub(crate) fn split_appended(bytes: &[u8]) -> Result<XmlSections<'_>> {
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

pub(crate) struct Arrays<'a> {
    endian: Endian,
    header_bytes: usize,
    compressed: bool,
    appended: Option<&'a [u8]>,
    app_encoding: String,
    offsets: Vec<usize>,
    remaining: Cell<usize>,
}
impl<'a> Arrays<'a> {
    pub(crate) fn new(
        root: Node<'_, '_>,
        appended: Option<&'a [u8]>,
        budget: usize,
    ) -> Result<Self> {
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
        Ok(Self {
            endian,
            header_bytes,
            compressed,
            appended,
            app_encoding: app_encoding.to_owned(),
            offsets,
            remaining: Cell::new(budget),
        })
    }
    pub(crate) fn read(&self, node: Node<'_, '_>, maximum: usize) -> Result<Vec<f64>> {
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
                    "Int64" => exact_signed(self.endian.u64(b)? as i64)?,
                    "UInt64" => exact_unsigned(self.endian.u64(b)?)?,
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
pub(crate) fn integer_type(kind: &str) -> bool {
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
        "Int64" => exact_signed(token.parse().map_err(|_| malformed())?)?,
        "UInt64" => exact_unsigned(token.parse().map_err(|_| malformed())?)?,
        "Float32" => parse!(f32),
        "Float64" => parse!(f64),
        _ => return Err(malformed()),
    })
}

fn exact_signed(value: i64) -> Result<f64> {
    if value.unsigned_abs() > (1u64 << 53) {
        return Err(Error::Unsupported("VTK integer exceeds exact f64 range"));
    }
    Ok(value as f64)
}
fn exact_unsigned(value: u64) -> Result<f64> {
    if value > (1u64 << 53) {
        return Err(Error::Unsupported("VTK integer exceeds exact f64 range"));
    }
    Ok(value as f64)
}
