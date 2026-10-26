use super::wire::Encapsulated;
use crate::util::{Endian, malformed, product, slice};
use hemo_core::{Error, Result};
use std::io::Cursor;

#[derive(Clone, Copy)]
pub(super) enum Codec {
    Rle,
    Jpeg,
}
impl Codec {
    pub fn for_syntax(uid: &str) -> Option<Self> {
        match uid {
            "1.2.840.10008.1.2.5" => Some(Self::Rle),
            "1.2.840.10008.1.2.4.50"
            | "1.2.840.10008.1.2.4.51"
            | "1.2.840.10008.1.2.4.57"
            | "1.2.840.10008.1.2.4.70" => Some(Self::Jpeg),
            _ => None,
        }
    }
    pub fn decode(
        self,
        bytes: &[u8],
        columns: usize,
        rows: usize,
        allocated: usize,
        limit: usize,
    ) -> Result<Vec<u8>> {
        let pixels = product(columns, rows, limit)?;
        let expected = product(pixels, allocated / 8, limit)?;
        match self {
            Self::Rle => rle(bytes, pixels, allocated / 8, expected),
            Self::Jpeg => {
                let mut decoder = jpeg_decoder::Decoder::new(Cursor::new(bytes));
                decoder.set_max_decoding_buffer_size(limit);
                decoder.read_info().map_err(|_| malformed())?;
                let info = decoder.info().ok_or_else(malformed)?;
                if info.width as usize != columns
                    || info.height as usize != rows
                    || !matches!(
                        (info.pixel_format, allocated),
                        (jpeg_decoder::PixelFormat::L8, 8) | (jpeg_decoder::PixelFormat::L16, 16)
                    )
                {
                    return Err(Error::InvalidInput(
                        "JPEG dimensions or component type disagree with DICOM metadata",
                    ));
                }
                let mut output = decoder.decode().map_err(|_| malformed())?;
                if output.len() != expected {
                    return Err(malformed());
                }
                // jpeg-decoder emits native-endian 16-bit samples; compressed
                // DICOM uses Explicit VR Little Endian around the pixel stream.
                if cfg!(target_endian = "big") && allocated == 16 {
                    for value in output.as_chunks_mut::<2>().0 {
                        value.swap(0, 1);
                    }
                }
                Ok(output)
            }
        }
    }
}

pub(super) fn frame_ranges(
    data: &Encapsulated<'_>,
    count: usize,
) -> Result<Vec<std::ops::Range<usize>>> {
    if data.fragments.is_empty() {
        return Err(malformed());
    }
    if data.offset_table.is_empty() {
        if count == 1 {
            return Ok(std::iter::once(0..data.fragments.len()).collect());
        }
        if data.fragments.len() == count {
            return Ok((0..count).map(|i| i..i + 1).collect());
        }
        return Err(Error::Unsupported(
            "fragmented multiframe DICOM needs a basic offset table",
        ));
    }
    if data.offset_table.len() != count * 4 {
        return Err(malformed());
    }
    let offsets = data
        .offset_table
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| Endian::Little.u32(b).map(|v| v as usize))
        .collect::<Result<Vec<_>>>()?;
    if offsets[0] != 0 || offsets.windows(2).any(|w| w[0] >= w[1]) {
        return Err(malformed());
    }
    let starts = offsets
        .iter()
        .map(|offset| {
            data.fragments
                .binary_search_by_key(offset, |f| f.offset)
                .map_err(|_| malformed())
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((0..count)
        .map(|i| starts[i]..starts.get(i + 1).copied().unwrap_or(data.fragments.len()))
        .collect())
}

fn rle(bytes: &[u8], pixels: usize, segments: usize, expected: usize) -> Result<Vec<u8>> {
    slice(bytes, 0, 64)?;
    if Endian::Little.u32(bytes)? as usize != segments || !(1..=4).contains(&segments) {
        return Err(malformed());
    }
    let offsets = (0..segments)
        .map(|i| {
            Endian::Little
                .u32(&bytes[4 * (i + 1)..])
                .map(|v| v as usize)
        })
        .collect::<Result<Vec<_>>>()?;
    if offsets[0] != 64
        || offsets.windows(2).any(|w| w[0] >= w[1])
        || offsets.iter().any(|&v| v >= bytes.len())
    {
        return Err(malformed());
    }
    if bytes[4 * (segments + 1)..64].iter().any(|&b| b != 0) {
        return Err(malformed());
    }
    let mut output = vec![0; expected];
    for s in 0..segments {
        let data = slice(
            bytes,
            offsets[s],
            offsets.get(s + 1).copied().unwrap_or(bytes.len()) - offsets[s],
        )?;
        let mut at = 0;
        let mut decoded = 0;
        while decoded < pixels {
            let instruction = *data.get(at).ok_or_else(malformed)? as i8;
            at += 1;
            if instruction >= 0 {
                let count = instruction as usize + 1;
                if count > pixels - decoded {
                    return Err(malformed());
                }
                for &value in slice(data, at, count)? {
                    output[decoded * segments + segments - 1 - s] = value;
                    decoded += 1;
                }
                at += count;
            } else if instruction != -128 {
                let count = (1i16 - instruction as i16) as usize;
                if count > pixels - decoded {
                    return Err(malformed());
                }
                let value = *data.get(at).ok_or_else(malformed)?;
                at += 1;
                for _ in 0..count {
                    output[decoded * segments + segments - 1 - s] = value;
                    decoded += 1;
                }
            }
        }
        // Each segment can have one padding byte, or explicit PackBits no-ops.
        let tail = &data[at..];
        if !(tail.is_empty() || tail == [0] || tail.iter().all(|&b| b == 128)) {
            return Err(malformed());
        }
    }
    Ok(output)
}
