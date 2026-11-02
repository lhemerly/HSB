//! Native, deflated, RLE and JPEG DICOM Part 10 CT/MR image-stack ingestion. Slice order
//! comes from physical positions, never filenames or InstanceNumber. Enhanced
//! shared/per-frame geometry and rescale functional groups are supported.
mod codecs;
mod timing;
mod wire;

pub use timing::{CardiacPhase, TimingPolicy, nominal_cardiac_phase};

use crate::{
    Limits,
    util::{Endian, malformed, number, product, slice},
};
use codecs::{Codec, frame_ranges};
use hemo_core::{Error, Result, error::positive};
use hemo_geom::{
    Point3, Vector3,
    segmentation::{GridGeometry, ScalarGrid},
};
use std::io::Read;
use wire::{Elements, Parser, Syntax, Tag, bytes, items, text};
use zeroize::Zeroizing;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Modality {
    Ct,
    Mr,
}

/// DICOM grayscale display polarity; voxel values remain modality-rescaled.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhotometricInterpretation {
    Monochrome1,
    Monochrome2,
}

/// Raw images are intentionally not serializable. Axis vectors encode the
/// full voxel-to-patient affine in metres, including regular gantry tilt.
pub struct VoxelVolume {
    dimensions: [usize; 3],
    origin_m: Point3<f64>,
    voxel_axes_m: [Vector3<f64>; 3],
    max_slice_origin_fit_error_m: Option<f64>,
    voxels: Zeroizing<Vec<f32>>,
    modality: Modality,
    photometric: PhotometricInterpretation,
    biped_patient_coordinates: bool,
}
impl VoxelVolume {
    pub fn dimensions(&self) -> [usize; 3] {
        self.dimensions
    }
    pub fn origin_m(&self) -> Point3<f64> {
        self.origin_m
    }
    pub fn voxel_axes_m(&self) -> [Vector3<f64>; 3] {
        self.voxel_axes_m
    }
    /// Maximum distance from a source slice origin to the regular affine fit.
    /// `None` means only one slice was available; this is not a registration uncertainty.
    pub fn max_slice_origin_fit_error_m(&self) -> Option<f64> {
        self.max_slice_origin_fit_error_m
    }
    /// Modality-rescaled values, before windowing/VOI or display inversion.
    pub fn voxels(&self) -> &[f32] {
        &self.voxels
    }
    pub fn modality(&self) -> Modality {
        self.modality
    }
    pub fn photometric_interpretation(&self) -> PhotometricInterpretation {
        self.photometric
    }
    /// Whether every instance uses the DICOM BIPED patient coordinate convention.
    pub fn biped_patient_coordinates(&self) -> bool {
        self.biped_patient_coordinates
    }
    /// Borrow physical voxel intensities for geometry algorithms without copying
    /// image data or carrying DICOM metadata across the module boundary.
    pub fn scalar_grid(&self) -> Result<ScalarGrid<'_>> {
        ScalarGrid::new(
            GridGeometry::new(self.dimensions, self.origin_m, self.voxel_axes_m)?,
            &self.voxels,
        )
    }
    pub fn voxel_position(&self, index: [usize; 3]) -> Result<Point3<f64>> {
        if index.iter().zip(self.dimensions).any(|(&i, n)| i >= n) {
            return Err(Error::InvalidInput("voxel index out of bounds"));
        }
        Ok(self.origin_m
            + self.voxel_axes_m[0] * index[0] as f64
            + self.voxel_axes_m[1] * index[1] as f64
            + self.voxel_axes_m[2] * index[2] as f64)
    }
}

pub trait DicomSeriesParser: Send + Sync {
    fn parse_series(&self, instances: &[&[u8]], limits: Limits) -> Result<VoxelVolume>;
}
pub struct NativeDicomParser;
struct Frame {
    origin: Point3<f64>,
    x: Vector3<f64>,
    y: Vector3<f64>,
    spacing_hint: f64,
    pixels: Zeroizing<Vec<f32>>,
}
struct Identity {
    series: Vec<u8>,
    reference: Vec<u8>,
    modality: Modality,
    dimensions: [usize; 2],
    photometric: PhotometricInterpretation,
}

impl DicomSeriesParser for NativeDicomParser {
    fn parse_series(&self, instances: &[&[u8]], limits: Limits) -> Result<VoxelVolume> {
        self.parse_series_with_timing_policy(instances, limits, TimingPolicy::Exact)
    }
}

impl NativeDicomParser {
    pub fn parse_series_with_timing_policy(
        &self,
        instances: &[&[u8]],
        limits: Limits,
        timing_policy: TimingPolicy,
    ) -> Result<VoxelVolume> {
        if instances.is_empty() || instances.len() > 100_000 {
            return Err(Error::InvalidInput("DICOM series size"));
        }
        let mut total_bytes = 0usize;
        let mut total_voxels = 0usize;
        let mut identity: Option<Identity> = None;
        let mut temporal: Option<(Option<u32>, Option<u32>)> = None;
        let mut classic_trigger: Option<Option<f64>> = None;
        let mut cardiac_phase: Option<CardiacPhase> = None;
        let mut biped_patient_coordinates = true;
        let mut frames = Vec::new();
        for &instance in instances {
            limits.check_input(instance)?;
            total_bytes = total_bytes
                .checked_add(instance.len())
                .ok_or(Error::ResourceLimit("DICOM series bytes"))?;
            if total_bytes > limits.input_bytes {
                return Err(Error::ResourceLimit("DICOM series bytes"));
            }
            if slice(instance, 128, 4)? != b"DICM" {
                return Err(Error::Unsupported(
                    "DICOM input requires Part 10 file metadata",
                ));
            }
            let mut parser = Parser::new(instance, 132);
            let meta = parser.metadata()?;
            let transfer = text(&meta, (0x0002, 0x0010))?;
            let codec = Codec::for_syntax(transfer);
            let (syntax, deflated) = match transfer {
                "1.2.840.10008.1.2" => (
                    Syntax {
                        endian: Endian::Little,
                        explicit: false,
                    },
                    false,
                ),
                "1.2.840.10008.1.2.1" => (
                    Syntax {
                        endian: Endian::Little,
                        explicit: true,
                    },
                    false,
                ),
                "1.2.840.10008.1.2.2" => (
                    Syntax {
                        endian: Endian::Big,
                        explicit: true,
                    },
                    false,
                ),
                "1.2.840.10008.1.2.1.99" => (
                    Syntax {
                        endian: Endian::Little,
                        explicit: true,
                    },
                    true,
                ),
                _ if codec.is_some() => (
                    Syntax {
                        endian: Endian::Little,
                        explicit: true,
                    },
                    false,
                ),
                _ => {
                    return Err(Error::Unsupported(
                        "DICOM pixel transfer syntax needs a bounded codec adapter",
                    ));
                }
            };
            let inflated;
            let dataset = if deflated {
                let mut decoder = flate2::read::DeflateDecoder::new(parser.remaining());
                let mut data = Vec::new();
                decoder
                    .by_ref()
                    .take(limits.decoded_bytes as u64 + 1)
                    .read_to_end(&mut data)
                    .map_err(|_| malformed())?;
                if data.len() > limits.decoded_bytes {
                    return Err(Error::ResourceLimit("deflated DICOM dataset size"));
                }
                let tail = &parser.remaining()[decoder.total_in() as usize..];
                if !(tail.is_empty() || tail == [0]) {
                    return Err(malformed());
                }
                inflated = Zeroizing::new(data);
                inflated.as_slice()
            } else {
                parser.remaining()
            };
            let mut parser = Parser::new(dataset, 0);
            let elements = parser.dataset(syntax)?;
            if elements.contains_key(&(0x0010, 0x2210))
                && text(&elements, (0x0010, 0x2210))? != "BIPED"
            {
                biped_patient_coordinates = false;
            }
            let modality = match text(&elements, (0x0008, 0x0060))? {
                "CT" => Modality::Ct,
                "MR" => Modality::Mr,
                _ => return Err(Error::Unsupported("DICOM modality must be CT or MR")),
            };
            let rows = us(&elements, (0x0028, 0x0010), syntax.endian)? as usize;
            let columns = us(&elements, (0x0028, 0x0011), syntax.endian)? as usize;
            if rows == 0 || columns == 0 {
                return Err(malformed());
            }
            let photometric = match text(&elements, (0x0028, 0x0004))? {
                "MONOCHROME1" => PhotometricInterpretation::Monochrome1,
                "MONOCHROME2" => PhotometricInterpretation::Monochrome2,
                _ => return Err(Error::Unsupported("DICOM color pixels")),
            };
            let current = Identity {
                series: uid(&elements, (0x0020, 0x000e))?,
                reference: uid(&elements, (0x0020, 0x0052))?,
                modality,
                dimensions: [columns, rows],
                photometric,
            };
            if let Some(expected) = &identity {
                if expected.series != current.series
                    || expected.reference != current.reference
                    || expected.modality != current.modality
                    || expected.dimensions != current.dimensions
                    || expected.photometric != current.photometric
                {
                    return Err(Error::InvalidInput(
                        "DICOM instances do not form one spatial image series",
                    ));
                }
            } else {
                identity = Some(current);
            }
            if us(&elements, (0x0028, 0x0002), syntax.endian)? != 1 {
                return Err(Error::Unsupported("DICOM color pixels"));
            }
            if elements.contains_key(&(0x0028, 0x3000)) {
                return Err(Error::Unsupported("DICOM modality LUT sequence"));
            }
            let count = if elements.contains_key(&(0x0028, 0x0008)) {
                text(&elements, (0x0028, 0x0008))?
                    .parse::<usize>()
                    .map_err(|_| malformed())?
            } else {
                1
            };
            if count == 0 || count > 100_000 || frames.len() + count > 100_000 {
                return Err(Error::ResourceLimit("DICOM frame count"));
            }
            if timing_policy == TimingPolicy::NominalCardiacCycleBins
                && (count != 1
                    || modality != Modality::Mr
                    || elements.contains_key(&(0x5200, 0x9229))
                    || elements.contains_key(&(0x5200, 0x9230)))
            {
                return Err(Error::Unsupported(
                    "nominal cycle bins require classic single-frame MR",
                ));
            }
            if count == 1 {
                let value = if elements.contains_key(&(0x0018, 0x1060)) {
                    let text = text(&elements, (0x0018, 0x1060))?;
                    if text.len() > 16 {
                        return Err(malformed());
                    }
                    if text.is_empty() {
                        None
                    } else {
                        Some(number(text)?)
                    }
                } else {
                    None
                };
                if timing_policy == TimingPolicy::NominalCardiacCycleBins {
                    let integer = |tag| -> Result<u32> {
                        let value = text(&elements, tag)?;
                        if value.len() > 12 {
                            return Err(malformed());
                        }
                        let n = value.parse::<i32>().map_err(|_| malformed())?;
                        if n <= 0 {
                            return Err(malformed());
                        }
                        Ok(n as u32)
                    };
                    let nominal = integer((0x0018, 0x1062))?;
                    let images = integer((0x0018, 0x1090))?;
                    let phase = nominal_cardiac_phase(
                        value.ok_or(Error::InvalidInput("cardiac trigger time required"))?,
                        f64::from(nominal),
                        images,
                    )?;
                    if cardiac_phase.is_some_and(|expected| expected != phase) {
                        return Err(Error::InvalidInput("inconsistent nominal cardiac phase"));
                    }
                    cardiac_phase = Some(phase);
                } else if let Some(expected) = classic_trigger {
                    if expected != value {
                        return Err(Error::InvalidInput(
                            "inconsistent DICOM trigger time; select one time point",
                        ));
                    }
                } else {
                    classic_trigger = Some(value);
                }
            }
            let plane = product(rows, columns, limits.voxels)?;
            let voxels = product(plane, count, limits.voxels)?;
            total_voxels = total_voxels
                .checked_add(voxels)
                .ok_or(Error::ResourceLimit("DICOM voxel count"))?;
            if total_voxels > limits.voxels || total_voxels > limits.decoded_bytes / 4 {
                return Err(Error::ResourceLimit("DICOM voxel count"));
            }
            let allocated = us(&elements, (0x0028, 0x0100), syntax.endian)? as usize;
            let stored = us(&elements, (0x0028, 0x0101), syntax.endian)? as usize;
            let high = us(&elements, (0x0028, 0x0102), syntax.endian)? as usize;
            let signed = us(&elements, (0x0028, 0x0103), syntax.endian)?;
            if !matches!(allocated, 8 | 16 | 32)
                || stored == 0
                || stored > allocated
                || high >= allocated
                || high + 1 < stored
                || signed > 1
            {
                return Err(Error::Unsupported("DICOM integer pixel representation"));
            }
            let expected = product(voxels, allocated / 8, limits.decoded_bytes)?;
            let (pixel_bytes, encapsulated, ranges) = if codec.is_some() {
                let Some(wire::Value::PixelFragments(data)) = elements.get(&(0x7fe0, 0x0010))
                else {
                    return Err(malformed());
                };
                (&[][..], Some(data), frame_ranges(data, count)?)
            } else {
                let pixel_bytes = bytes(&elements, (0x7fe0, 0x0010))?;
                if pixel_bytes.len() != expected + expected % 2 {
                    return Err(malformed());
                }
                (pixel_bytes, None, Vec::new())
            };
            let shared = if elements.contains_key(&(0x5200, 0x9229)) {
                Some(single(items(&elements, (0x5200, 0x9229))?)?)
            } else {
                None
            };
            let per_frame = if elements.contains_key(&(0x5200, 0x9230)) {
                let groups = items(&elements, (0x5200, 0x9230))?;
                if groups.len() != count {
                    return Err(malformed());
                }
                Some(groups)
            } else {
                None
            };
            for i in 0..count {
                let group = per_frame.map(|items| &items[i]);
                let classic = if elements.contains_key(&(0x0020, 0x0100)) {
                    let value = text(&elements, (0x0020, 0x0100))?;
                    if value.len() > 12 {
                        return Err(malformed());
                    }
                    let value = value.parse::<i32>().map_err(|_| malformed())?;
                    if value <= 0 {
                        return Err(malformed());
                    }
                    Some(value as u32)
                } else {
                    None
                };
                let index = if let Some(group) = group.filter(|g| g.contains_key(&(0x0020, 0x9111)))
                {
                    let content = single(items(group, (0x0020, 0x9111))?)?;
                    if content.contains_key(&(0x0020, 0x9128)) {
                        let value = bytes(content, (0x0020, 0x9128))?;
                        if value.len() != 4 {
                            return Err(malformed());
                        }
                        let value = syntax.endian.u32(value)?;
                        if value == 0 {
                            return Err(malformed());
                        }
                        Some(value)
                    } else {
                        None
                    }
                } else {
                    None
                };
                let marker = (classic, index);
                if let Some(phase) = cardiac_phase
                    && classic.is_some_and(|position| position != phase.index)
                {
                    return Err(Error::InvalidInput(
                        "source temporal position contradicts nominal cardiac phase",
                    ));
                }
                if let Some(expected) = temporal {
                    if expected != marker {
                        return Err(Error::InvalidInput("inconsistent DICOM temporal position"));
                    }
                } else {
                    temporal = Some(marker);
                }
                let orientation =
                    attribute(&elements, shared, group, (0x0020, 0x9116), (0x0020, 0x0037))?;
                let orientation = decimals::<6>(orientation)?;
                let x = Vector3::new(orientation[0], orientation[1], orientation[2]);
                let y = Vector3::new(orientation[3], orientation[4], orientation[5]);
                if (x.norm() - 1.0).abs() > 1e-5
                    || (y.norm() - 1.0).abs() > 1e-5
                    || x.dot(&y).abs() > 1e-5
                {
                    return Err(Error::InvalidInput("DICOM orientation is not orthonormal"));
                }
                let spacing = decimals::<2>(attribute(
                    &elements,
                    shared,
                    group,
                    (0x0028, 0x9110),
                    (0x0028, 0x0030),
                )?)?;
                for value in spacing {
                    positive(value, "DICOM pixel spacing must be positive")?;
                }
                let hint = optional_attribute(
                    &elements,
                    shared,
                    group,
                    (0x0028, 0x9110),
                    (0x0018, 0x0088),
                )?
                .or(optional_attribute(
                    &elements,
                    shared,
                    group,
                    (0x0028, 0x9110),
                    (0x0018, 0x0050),
                )?)
                .map(decimals::<1>)
                .transpose()?
                .map(|v| v[0] * 0.001);
                let mut position = Point3::from(decimals::<3>(attribute(
                    &elements,
                    shared,
                    group,
                    (0x0020, 0x9113),
                    (0x0020, 0x0032),
                )?)?)
                    * 0.001;
                if per_frame.is_none() && count > 1 {
                    // Legacy multiframe input must explicitly specify distance
                    // between planes. Thickness alone does not establish it.
                    let dz = decimals::<1>(attribute(
                        &elements,
                        shared,
                        None,
                        (0x0028, 0x9110),
                        (0x0018, 0x0088),
                    )?)?[0]
                        * 0.001;
                    positive(dz, "DICOM frame spacing must be positive")?;
                    position += x.cross(&y) * dz * i as f64;
                }
                let slope = optional_attribute(
                    &elements,
                    shared,
                    group,
                    (0x0028, 0x9145),
                    (0x0028, 0x1053),
                )?;
                let intercept = optional_attribute(
                    &elements,
                    shared,
                    group,
                    (0x0028, 0x9145),
                    (0x0028, 0x1052),
                )?;
                // Match the established DICOM pixel decoder's independent
                // defaults. Some exported MR volumes retain an intercept but
                // omit the identity slope. Present values remain strictly
                // parsed; malformed and zero slopes are never defaulted.
                let slope = slope.map(decimals::<1>).transpose()?.map_or(1.0, |v| v[0]);
                let intercept = intercept
                    .map(decimals::<1>)
                    .transpose()?
                    .map_or(0.0, |v| v[0]);
                if slope == 0.0 {
                    return Err(malformed());
                }
                let mut pixels = Zeroizing::new(Vec::with_capacity(plane));
                let stride = allocated / 8;
                let mask = (1u64 << stored) - 1;
                let decoded;
                let frame_bytes = if let (Some(codec), Some(encapsulated)) = (codec, encapsulated) {
                    let mut compressed = Zeroizing::new(Vec::new());
                    for fragment in &encapsulated.fragments[ranges[i].clone()] {
                        if fragment.bytes.len()
                            > limits.input_bytes.saturating_sub(compressed.len())
                        {
                            return Err(Error::ResourceLimit("DICOM compressed frame size"));
                        }
                        compressed.extend_from_slice(fragment.bytes);
                    }
                    decoded = Zeroizing::new(codec.decode(
                        &compressed,
                        columns,
                        rows,
                        allocated,
                        limits.decoded_bytes,
                    )?);
                    decoded.as_slice()
                } else {
                    &pixel_bytes[i * plane * stride..(i + 1) * plane * stride]
                };
                for pixel in frame_bytes.chunks_exact(stride) {
                    let raw = match allocated {
                        8 => pixel[0] as u64,
                        16 => syntax.endian.u16(pixel)? as u64,
                        32 => syntax.endian.u32(pixel)? as u64,
                        _ => return Err(malformed()),
                    };
                    let value = (raw >> (high + 1 - stored)) & mask;
                    let value = if signed == 1 && value & (1 << (stored - 1)) != 0 {
                        value as i64 - (1i64 << stored)
                    } else {
                        value as i64
                    };
                    let value = (value as f64 * slope + intercept) as f32;
                    if !value.is_finite() {
                        return Err(Error::Numerical("DICOM rescale overflow"));
                    }
                    pixels.push(value);
                }
                frames.push(Frame {
                    origin: position,
                    x: x * spacing[1] * 0.001,
                    y: y * spacing[0] * 0.001,
                    spacing_hint: hint.unwrap_or(f64::NAN),
                    pixels,
                });
            }
        }
        let identity = identity.ok_or_else(malformed)?;
        let first = frames.first().ok_or_else(malformed)?;
        let x = first.x;
        let y = first.y;
        let normal = x.cross(&y).try_normalize(1e-30).ok_or_else(malformed)?;
        for frame in &frames {
            if frame.origin.iter().any(|v| !v.is_finite() || v.abs() > 1e6)
                || (frame.x - x).norm() > 1e-5 * x.norm()
                || (frame.y - y).norm() > 1e-5 * y.norm()
            {
                return Err(Error::InvalidInput("inconsistent DICOM plane geometry"));
            }
        }
        frames.sort_by(|a, b| {
            a.origin
                .coords
                .dot(&normal)
                .total_cmp(&b.origin.coords.dot(&normal))
        });
        let origin = frames[0].origin;
        let (z, max_slice_origin_fit_error_m) = if frames.len() > 1 {
            for pair in frames.windows(2) {
                positive(
                    (pair[1].origin - pair[0].origin).dot(&normal),
                    "duplicate or reversed DICOM slice position",
                )?;
            }
            // Use the full stack rather than amplifying decimal rounding in
            // the first pair across every subsequent slice.
            let step = (frames[frames.len() - 1].origin - origin) / (frames.len() - 1) as f64;
            let mut max_error = 0.0_f64;
            for (i, frame) in frames.iter().enumerate() {
                let error = (frame.origin - origin - step * i as f64).norm();
                if error > step.norm() * 0.001 + 1e-7 {
                    return Err(Error::InvalidInput(
                        "nonuniform DICOM slice spacing needs resampling",
                    ));
                }
                max_error = max_error.max(error);
            }
            (step, Some(max_error))
        } else {
            positive(
                frames[0].spacing_hint,
                "single-plane DICOM needs slice spacing or thickness",
            )?;
            (normal * frames[0].spacing_hint, None)
        };
        let dimensions = [identity.dimensions[0], identity.dimensions[1], frames.len()];
        let mut voxels = Zeroizing::new(Vec::with_capacity(total_voxels));
        for frame in frames {
            voxels.extend_from_slice(&frame.pixels);
        }
        Ok(VoxelVolume {
            dimensions,
            origin_m: origin,
            voxel_axes_m: [x, y, z],
            max_slice_origin_fit_error_m,
            voxels,
            modality: identity.modality,
            photometric: identity.photometric,
            biped_patient_coordinates,
        })
    }
}

fn us(elements: &Elements<'_>, tag: Tag, endian: Endian) -> Result<u16> {
    let value = bytes(elements, tag)?;
    if value.len() != 2 {
        return Err(malformed());
    }
    endian.u16(value)
}
fn uid(elements: &Elements<'_>, tag: Tag) -> Result<Vec<u8>> {
    let value = text(elements, tag)?;
    if value.is_empty()
        || value.len() > 64
        || !value.bytes().all(|b| b.is_ascii_digit() || b == b'.')
    {
        return Err(malformed());
    }
    Ok(value.as_bytes().to_vec())
}
fn decimals<const N: usize>(bytes: &[u8]) -> Result<[f64; N]> {
    let text = std::str::from_utf8(bytes)
        .map_err(|_| malformed())?
        .trim_matches([' ', '\0']);
    let mut values = text.split('\\');
    let mut output = [0.0; N];
    for value in &mut output {
        *value = number(values.next().ok_or_else(malformed)?.trim())?;
    }
    if values.next().is_some() {
        return Err(malformed());
    }
    Ok(output)
}
fn single<'a, 'b>(groups: &'b [Elements<'a>]) -> Result<&'b Elements<'a>> {
    if groups.len() != 1 {
        return Err(malformed());
    }
    Ok(&groups[0])
}
fn attribute<'a>(
    root: &Elements<'a>,
    shared: Option<&Elements<'a>>,
    frame: Option<&Elements<'a>>,
    sequence: Tag,
    tag: Tag,
) -> Result<&'a [u8]> {
    optional_attribute(root, shared, frame, sequence, tag)?.ok_or(Error::InvalidInput(
        "required DICOM spatial attribute is missing",
    ))
}
fn optional_attribute<'a>(
    root: &Elements<'a>,
    shared: Option<&Elements<'a>>,
    frame: Option<&Elements<'a>>,
    sequence: Tag,
    tag: Tag,
) -> Result<Option<&'a [u8]>> {
    for group in [frame, shared].into_iter().flatten() {
        if group.contains_key(&sequence) {
            let item = single(items(group, sequence)?)?;
            if item.contains_key(&tag) {
                return bytes(item, tag).map(Some);
            }
        }
    }
    if root.contains_key(&tag) {
        bytes(root, tag).map(Some)
    } else {
        Ok(None)
    }
}
