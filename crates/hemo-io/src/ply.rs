use crate::{
    mesh::MeshBuilder,
    util::{Endian, finite, integer, malformed, number, slice},
};
use hemo_core::{Error, Result};
use hemo_geom::Point3;

#[derive(Clone, Copy)]
enum Scalar {
    I8,
    U8,
    I16,
    U16,
    I32,
    U32,
    F32,
    F64,
}
impl Scalar {
    fn parse(s: &str) -> Result<Self> {
        Ok(match s {
            "char" | "int8" => Self::I8,
            "uchar" | "uint8" => Self::U8,
            "short" | "int16" => Self::I16,
            "ushort" | "uint16" => Self::U16,
            "int" | "int32" => Self::I32,
            "uint" | "uint32" => Self::U32,
            "float" | "float32" => Self::F32,
            "double" | "float64" => Self::F64,
            _ => return Err(Error::Unsupported("PLY scalar type")),
        })
    }
    fn size(self) -> usize {
        match self {
            Self::I8 | Self::U8 => 1,
            Self::I16 | Self::U16 => 2,
            Self::I32 | Self::U32 | Self::F32 => 4,
            Self::F64 => 8,
        }
    }
    fn is_integer(self) -> bool {
        !matches!(self, Self::F32 | Self::F64)
    }
    fn valid(self, v: f64) -> bool {
        if self.is_integer() && v.fract() != 0.0 {
            return false;
        }
        match self {
            Self::I8 => (-128.0..=127.0).contains(&v),
            Self::U8 => (0.0..=255.0).contains(&v),
            Self::I16 => (-32768.0..=32767.0).contains(&v),
            Self::U16 => (0.0..=65535.0).contains(&v),
            Self::I32 => (i32::MIN as f64..=i32::MAX as f64).contains(&v),
            Self::U32 => (0.0..=u32::MAX as f64).contains(&v),
            Self::F32 => (v as f32).is_finite(),
            Self::F64 => v.is_finite(),
        }
    }
}
struct Property {
    name: String,
    scalar: Scalar,
    list_count: Option<Scalar>,
}
struct Element {
    name: String,
    count: usize,
    properties: Vec<Property>,
}
enum Reader<'a> {
    Ascii(std::str::SplitWhitespace<'a>),
    Binary {
        bytes: &'a [u8],
        offset: usize,
        endian: Endian,
    },
}
impl Reader<'_> {
    fn read(&mut self, scalar: Scalar) -> Result<f64> {
        let value = match self {
            Self::Ascii(tokens) => number(tokens.next().ok_or_else(malformed)?)?,
            Self::Binary {
                bytes,
                offset,
                endian,
            } => {
                let bytes = slice(bytes, *offset, scalar.size())?;
                *offset += scalar.size();
                match scalar {
                    Scalar::I8 => bytes[0] as i8 as f64,
                    Scalar::U8 => bytes[0] as f64,
                    Scalar::I16 => endian.u16(bytes)? as i16 as f64,
                    Scalar::U16 => endian.u16(bytes)? as f64,
                    Scalar::I32 => endian.u32(bytes)? as i32 as f64,
                    Scalar::U32 => endian.u32(bytes)? as f64,
                    Scalar::F32 => f32::from_bits(endian.u32(bytes)?) as f64,
                    Scalar::F64 => f64::from_bits(endian.u64(bytes)?),
                }
            }
        };
        if !scalar.valid(value) {
            return Err(malformed());
        }
        finite(value)
    }
    fn finished(&mut self) -> bool {
        match self {
            Self::Ascii(tokens) => tokens.next().is_none(),
            Self::Binary { bytes, offset, .. } => *offset == bytes.len(),
        }
    }
}

pub(crate) fn parse(bytes: &[u8], output: &mut MeshBuilder) -> Result<()> {
    let mut end = 0;
    let mut found = false;
    for line in bytes.split_inclusive(|&b| b == b'\n') {
        end += line.len();
        if end > 1_000_000 {
            return Err(Error::ResourceLimit("PLY header size"));
        }
        if line.trim_ascii() == b"end_header" {
            found = true;
            break;
        }
    }
    if !found {
        return Err(malformed());
    }
    let header = std::str::from_utf8(&bytes[..end]).map_err(|_| malformed())?;
    let mut lines = header.lines();
    if lines.next() != Some("ply") {
        return Err(malformed());
    }
    let mut encoding = None;
    let mut elements: Vec<Element> = Vec::new();
    for line in lines {
        let parts: Vec<_> = line.split_whitespace().take(6).collect();
        match parts.as_slice() {
            [] | ["end_header"] => {}
            ["comment", ..] | ["obj_info", ..] => {}
            ["format", format, "1.0"] if encoding.is_none() => encoding = Some(*format),
            ["element", name, count] => {
                if elements.len() >= 32 || elements.iter().any(|e| e.name == *name) {
                    return Err(malformed());
                }
                let count = integer(count)?;
                let limit = match *name {
                    "vertex" => output.options.limits.vertices,
                    "face" => output.options.limits.triangles,
                    _ => 1_000_000,
                };
                if count > limit {
                    return Err(Error::ResourceLimit("PLY element count"));
                }
                elements.push(Element {
                    name: name.to_string(),
                    count,
                    properties: Vec::new(),
                });
            }
            ["property", kind, name] => add_property(
                &mut elements,
                Property {
                    name: name.to_string(),
                    scalar: Scalar::parse(kind)?,
                    list_count: None,
                },
            )?,
            ["property", "list", count, kind, name] => {
                let count = Scalar::parse(count)?;
                if !count.is_integer() {
                    return Err(malformed());
                }
                add_property(
                    &mut elements,
                    Property {
                        name: name.to_string(),
                        scalar: Scalar::parse(kind)?,
                        list_count: Some(count),
                    },
                )?;
            }
            _ => return Err(malformed()),
        }
    }
    let mut reader = match encoding {
        Some("ascii") => Reader::Ascii(
            std::str::from_utf8(&bytes[end..])
                .map_err(|_| malformed())?
                .split_whitespace(),
        ),
        Some("binary_little_endian") => Reader::Binary {
            bytes: &bytes[end..],
            offset: 0,
            endian: Endian::Little,
        },
        Some("binary_big_endian") => Reader::Binary {
            bytes: &bytes[end..],
            offset: 0,
            endian: Endian::Big,
        },
        _ => return Err(Error::Unsupported("PLY encoding")),
    };
    let mut faces = Vec::new();
    let mut index_count = 0usize;
    for element in &elements {
        if element.properties.is_empty() {
            return Err(malformed());
        }
        for _ in 0..element.count {
            let mut xyz = [None; 3];
            let mut face = None;
            for property in &element.properties {
                if let Some(count_type) = property.list_count {
                    let count = reader.read(count_type)?;
                    if !(0.0..=4096.0).contains(&count) {
                        return Err(Error::ResourceLimit("PLY list length"));
                    }
                    let selected = element.name == "face"
                        && matches!(property.name.as_str(), "vertex_indices" | "vertex_index");
                    if selected && (!property.scalar.is_integer() || face.is_some()) {
                        return Err(malformed());
                    }
                    let mut indices = Vec::new();
                    for _ in 0..count as usize {
                        let value = reader.read(property.scalar)?;
                        if selected {
                            if !(0.0..=u32::MAX as f64).contains(&value) {
                                return Err(malformed());
                            }
                            index_count += 1;
                            if index_count > output.options.limits.decoded_bytes / 4 {
                                return Err(Error::ResourceLimit("PLY connectivity size"));
                            }
                            indices.push(value as u32);
                        }
                    }
                    if selected {
                        face = Some(indices);
                    }
                } else {
                    let value = reader.read(property.scalar)?;
                    if element.name == "vertex"
                        && let Some(i) = ["x", "y", "z"]
                            .iter()
                            .position(|&name| name == property.name)
                    {
                        xyz[i] = Some(value);
                    }
                }
            }
            if element.name == "vertex" {
                output.vertex(Point3::new(
                    xyz[0].ok_or_else(malformed)?,
                    xyz[1].ok_or_else(malformed)?,
                    xyz[2].ok_or_else(malformed)?,
                ))?;
            }
            if element.name == "face" {
                faces.push(face.ok_or_else(malformed)?);
            }
        }
    }
    if !reader.finished() {
        return Err(malformed());
    }
    for face in faces {
        output.polygon(&face)?;
    }
    Ok(())
}
fn add_property(elements: &mut [Element], property: Property) -> Result<()> {
    let element = elements.last_mut().ok_or_else(malformed)?;
    if element.properties.len() >= 64 || element.properties.iter().any(|p| p.name == property.name)
    {
        return Err(malformed());
    }
    element.properties.push(property);
    Ok(())
}
