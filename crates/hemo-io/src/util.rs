use base64::Engine;
use hemo_core::{Error, Result};
use std::io::Read;

pub(crate) fn malformed() -> Error {
    Error::InvalidInput("malformed or inconsistent input data")
}

pub(crate) fn slice(bytes: &[u8], start: usize, len: usize) -> Result<&[u8]> {
    bytes
        .get(start..start.checked_add(len).ok_or_else(malformed)?)
        .ok_or_else(malformed)
}
pub(crate) fn product(a: usize, b: usize, limit: usize) -> Result<usize> {
    let size = a
        .checked_mul(b)
        .ok_or(Error::ResourceLimit("declared data size"))?;
    if size > limit {
        return Err(Error::ResourceLimit("declared data size"));
    }
    Ok(size)
}
pub(crate) fn finite(v: f64) -> Result<f64> {
    if v.is_finite() {
        Ok(v)
    } else {
        Err(malformed())
    }
}
pub(crate) fn number(s: &str) -> Result<f64> {
    finite(s.parse().map_err(|_| malformed())?)
}
pub(crate) fn integer(s: &str) -> Result<usize> {
    s.parse().map_err(|_| malformed())
}

pub(crate) fn base64_decode(bytes: &[u8], limit: usize) -> Result<Vec<u8>> {
    // VTK may encode its header and payload as separate padded base64 blocks.
    // Decode complete segments separately; never allow ignored trailing junk.
    let encoded_count = bytes.iter().filter(|b| !b.is_ascii_whitespace()).count();
    if encoded_count > limit.saturating_mul(4) {
        return Err(Error::ResourceLimit("decoded base64 size"));
    }
    let compact: Vec<u8> = bytes
        .iter()
        .copied()
        .filter(|b| !b.is_ascii_whitespace())
        .collect();
    let mut output = Vec::new();
    let mut start = 0;
    while start < compact.len() {
        let end = if let Some(i) = compact[start..].iter().position(|&b| b == b'=') {
            let mut end = start + i + 1;
            while compact.get(end) == Some(&b'=') {
                end += 1;
            }
            end
        } else {
            compact.len()
        };
        let encoded = &compact[start..end];
        let upper = encoded
            .len()
            .div_ceil(4)
            .checked_mul(3)
            .ok_or(Error::ResourceLimit("decoded base64 size"))?;
        // Up to two padding bytes do not contribute to the output.
        let padding = encoded.iter().rev().take_while(|&&b| b == b'=').count();
        if upper.saturating_sub(padding) > limit.saturating_sub(output.len()) {
            return Err(Error::ResourceLimit("decoded base64 size"));
        }
        let decoded = base64::engine::general_purpose::STANDARD
            .decode(encoded)
            .map_err(|_| malformed())?;
        if decoded.len() > limit.saturating_sub(output.len()) {
            return Err(Error::ResourceLimit("decoded base64 size"));
        }
        output.extend_from_slice(&decoded);
        start = end;
    }
    Ok(output)
}

pub(crate) fn inflate(bytes: &[u8], expected: usize) -> Result<Vec<u8>> {
    let mut decoder = flate2::read::ZlibDecoder::new(bytes);
    let mut output = Vec::new();
    decoder
        .by_ref()
        .take(expected as u64 + 1)
        .read_to_end(&mut output)
        .map_err(|_| malformed())?;
    if output.len() != expected || decoder.total_in() as usize != bytes.len() {
        return Err(malformed());
    }
    Ok(output)
}

#[derive(Clone, Copy)]
pub(crate) enum Endian {
    Little,
    Big,
}
impl Endian {
    pub fn u16(self, b: &[u8]) -> Result<u16> {
        let v = slice(b, 0, 2)?.try_into().map_err(|_| malformed())?;
        Ok(match self {
            Self::Little => u16::from_le_bytes(v),
            Self::Big => u16::from_be_bytes(v),
        })
    }
    pub fn u32(self, b: &[u8]) -> Result<u32> {
        let v = slice(b, 0, 4)?.try_into().map_err(|_| malformed())?;
        Ok(match self {
            Self::Little => u32::from_le_bytes(v),
            Self::Big => u32::from_be_bytes(v),
        })
    }
    pub fn u64(self, b: &[u8]) -> Result<u64> {
        let v = slice(b, 0, 8)?.try_into().map_err(|_| malformed())?;
        Ok(match self {
            Self::Little => u64::from_le_bytes(v),
            Self::Big => u64::from_be_bytes(v),
        })
    }
}
