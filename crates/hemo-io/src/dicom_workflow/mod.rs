//! Local, bounded classic Part 10 CT/MR grid ingestion. Axes map x-fastest
//! voxel indices to DICOM patient LPS in metres, including regular gantry tilt.
//! Reuses bounded Part 10 traversal and spatial admission rules from HEART
//! commit 230eaea6. Only native uncompressed single-frame images are admitted.
//! Ingestion validates pixel lengths and indexes the geometry. It does not
//! retain pixel intensities or perform intensity-based segmentation.
mod labels;
mod wire;
pub use labels::{RegisteredLabels, read_labels};

use crate::{
    Limits,
    util::{Endian, malformed, number},
};
use hemo_core::{Error, Result};
use nalgebra::Vector3;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, fs, io::Read, path::Path};
use wire::{Elements, Parser, Syntax, Tag, bytes, text};
use zeroize::Zeroizing;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SeriesGrid {
    pub dimensions: [usize; 3],
    pub origin_m: [f64; 3],
    pub axes_m: [[f64; 3]; 3],
    pub series_uid: String,
    pub frame_uid: String,
    pub source_sha256: Vec<String>,
}

fn bounded_file(path: &Path, limit: usize) -> Result<Vec<u8>> {
    let meta =
        fs::symlink_metadata(path).map_err(|_| Error::InvalidInput("local file unavailable"))?;
    if !meta.is_file() || meta.len() > limit as u64 {
        return Err(Error::ResourceLimit("regular local file size"));
    }
    let file = fs::File::open(path).map_err(|_| Error::InvalidInput("local file unavailable"))?;
    let mut bytes = Vec::with_capacity(meta.len() as usize);
    file.take(limit as u64 + 1)
        .read_to_end(&mut bytes)
        .map_err(|_| Error::InvalidInput("local file unreadable"))?;
    if bytes.len() > limit {
        return Err(Error::ResourceLimit("local file size"));
    }
    Ok(bytes)
}

fn decimals<const N: usize>(s: &str) -> Result<[f64; N]> {
    let mut values = s.split('\\');
    let mut out = [0.0; N];
    for dst in &mut out {
        *dst = number(values.next().ok_or_else(malformed)?.trim())?;
    }
    if values.next().is_some() {
        return Err(malformed());
    }
    Ok(out)
}

fn uid<'a>(data: &Elements<'a>, tag: Tag) -> Result<&'a str> {
    let value = text(data, tag)?;
    if value.len() > 64
        || !value
            .split('.')
            .all(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()))
    {
        return Err(malformed());
    }
    Ok(value)
}

#[derive(PartialEq)]
struct Identity {
    frame: String,
    study: String,
    modality: String,
    polarity: String,
    temporal: Option<u32>,
    trigger: Option<f64>,
    dims: [usize; 2],
}
struct Plane {
    id: Identity,
    sop: String,
    pos: Vector3<f64>,
    x: Vector3<f64>,
    y: Vector3<f64>,
    thickness_m: Option<f64>,
    hash: String,
}

fn parse(data: &[u8], selected: Option<&str>) -> Result<(String, Option<Plane>)> {
    if data.get(128..132) != Some(b"DICM") {
        return Err(Error::Unsupported("DICOM Part 10 required"));
    }
    let mut parser = Parser::new(data, 132);
    let meta = parser.metadata()?;
    let syntax = match text(&meta, (2, 0x10))? {
        "1.2.840.10008.1.2" => Syntax {
            explicit: false,
            endian: Endian::Little,
        },
        "1.2.840.10008.1.2.1" => Syntax {
            explicit: true,
            endian: Endian::Little,
        },
        "1.2.840.10008.1.2.2" => Syntax {
            explicit: true,
            endian: Endian::Big,
        },
        _ => {
            return Err(Error::Unsupported(
                "only native uncompressed DICOM is supported",
            ));
        }
    };
    let elements = parser.dataset(syntax)?;
    let get = |tag| text(&elements, tag);
    let series = uid(&elements, (0x20, 0x0e))?.to_owned();
    if selected.is_some_and(|s| s != series) {
        return Ok((series, None));
    }
    let us = |tag| {
        let value = bytes(&elements, tag)?;
        if value.len() != 2 {
            return Err(malformed());
        }
        syntax.endian.u16(value)
    };
    let optional = |tag| {
        if elements.contains_key(&tag) {
            get(tag).map(Some)
        } else {
            Ok(None)
        }
    };
    let modality = get((8, 0x60))?;
    let polarity = get((0x28, 4))?;
    if !matches!(modality, "CT" | "MR")
        || !matches!(polarity, "MONOCHROME1" | "MONOCHROME2")
        || us((0x28, 2))? != 1
        || optional((0x28, 8))?.unwrap_or("1") != "1"
        || elements.contains_key(&(0x5200, 0x9229))
        || elements.contains_key(&(0x5200, 0x9230))
        || optional((0x10, 0x2210))?.unwrap_or("BIPED") != "BIPED"
    {
        return Err(Error::Unsupported(
            "requires classic single-frame grayscale BIPED CT or MR",
        ));
    }
    let cols = usize::from(us((0x28, 0x11))?);
    let rows = usize::from(us((0x28, 0x10))?);
    let bits = usize::from(us((0x28, 0x100))?);
    let stored = usize::from(us((0x28, 0x101))?);
    let high = usize::from(us((0x28, 0x102))?);
    if cols == 0
        || rows == 0
        || !matches!(bits, 8 | 16 | 32)
        || stored == 0
        || high >= bits
        || stored > high + 1
        || us((0x28, 0x103))? > 1
    {
        return Err(malformed());
    }
    let pixel_size = cols
        .checked_mul(rows)
        .and_then(|n| n.checked_mul(bits / 8))
        .ok_or_else(malformed)?;
    if bytes(&elements, (0x7fe0, 0x10))?.len() != pixel_size + pixel_size % 2 {
        return Err(Error::InvalidInput("DICOM pixel length mismatch"));
    }
    let o = decimals::<6>(get((0x20, 0x37))?)?;
    let x = Vector3::new(o[0], o[1], o[2]);
    let y = Vector3::new(o[3], o[4], o[5]);
    let [dy, dx] = decimals::<2>(get((0x28, 0x30))?)?;
    if dx <= 0.
        || dy <= 0.
        || (x.norm() - 1.).abs() > 1e-5
        || (y.norm() - 1.).abs() > 1e-5
        || x.dot(&y).abs() > 1e-5
    {
        return Err(Error::InvalidInput("invalid DICOM plane geometry"));
    }
    let pos = Vector3::from(decimals::<3>(get((0x20, 0x32))?)?) * 0.001;
    if pos.amax() > 100. || dx > 1000. || dy > 1000. {
        return Err(Error::InvalidInput(
            "DICOM coordinates exceed research grid bounds",
        ));
    }
    let temporal = optional((0x20, 0x100))?
        .map(|s| s.parse::<u32>().map_err(|_| malformed()))
        .transpose()?;
    let trigger = optional((0x18, 0x1060))?
        .filter(|s| !s.is_empty())
        .map(number)
        .transpose()?;
    let thickness_m = optional((0x18, 0x88))?
        .or(optional((0x18, 0x50))?)
        .map(number)
        .transpose()?
        .map(|v| v * 0.001);
    let id = Identity {
        frame: uid(&elements, (0x20, 0x52))?.into(),
        study: uid(&elements, (0x20, 0x0d))?.into(),
        modality: modality.into(),
        polarity: polarity.into(),
        temporal,
        trigger,
        dims: [cols, rows],
    };
    Ok((
        series,
        Some(Plane {
            id,
            sop: uid(&elements, (8, 0x18))?.into(),
            pos,
            x: x * (dx * 0.001),
            y: y * (dy * 0.001),
            thickness_m,
            hash: format!("{:x}", Sha256::digest(data)),
        }),
    ))
}

/// Read immediate .dcm files. Exact UIDs select a single series; ambiguous
/// directories require an explicit selector. Files are admitted and released
/// one at a time and arbitrary DICOM metadata never enters the job report.
pub fn read_series(dir: &Path, series_uid: Option<&str>) -> Result<SeriesGrid> {
    let mut planes = Vec::new();
    let mut series = BTreeSet::new();
    let limits = Limits::default();
    let mut remaining = limits.input_bytes;
    for (i, res) in fs::read_dir(dir)
        .map_err(|_| Error::InvalidInput("DICOM directory unavailable"))?
        .enumerate()
    {
        if i >= 10_000 {
            return Err(Error::ResourceLimit("DICOM directory entry count"));
        }
        let path = res.map_err(|_| malformed())?.path();
        if !path
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case("dcm"))
        {
            continue;
        }
        let data = Zeroizing::new(bounded_file(&path, remaining.min(32 * 1024 * 1024))?);
        remaining -= data.len();
        let (uid, plane) = parse(&data, series_uid)?;
        series.insert(uid);
        if series.len() > 1 && series_uid.is_none() {
            return Err(Error::InvalidInput(
                "multiple DICOM series; select series_uid",
            ));
        }
        if let Some(plane) = plane {
            planes.push(plane)
        }
    }
    // A filesystem's directory iteration order is unspecified. Select the
    // reference orientation deterministically even for rounded direction cosines.
    let first = planes
        .iter()
        .min_by(|a, b| a.sop.cmp(&b.sop))
        .ok_or(Error::InvalidInput("selected DICOM series has no images"))?;
    let [nx, ny] = first.id.dims;
    if nx
        .checked_mul(ny)
        .and_then(|area| area.checked_mul(planes.len()))
        .is_none_or(|n| n > limits.voxels)
    {
        return Err(Error::ResourceLimit("DICOM grid voxels"));
    }
    let x = first.x;
    let y = first.y;
    let normal = x.cross(&y).try_normalize(1e-30).ok_or_else(malformed)?;
    let mut sops = BTreeSet::new();
    for plane in &planes {
        if first.id != plane.id
            || (plane.x - x).norm() > 1e-5 * x.norm()
            || (plane.y - y).norm() > 1e-5 * y.norm()
            || !sops.insert(&plane.sop)
        {
            return Err(Error::InvalidInput(
                "inconsistent DICOM identity, phase, spacing, orientation or duplicate SOP instance",
            ));
        }
    }
    let frame_uid = first.id.frame.clone();
    planes.sort_by(|a, b| a.pos.dot(&normal).total_cmp(&b.pos.dot(&normal)));
    let origin = planes[0].pos;
    let z = if planes.len() > 1 {
        let step = (planes.last().ok_or_else(malformed)?.pos - origin) / (planes.len() - 1) as f64;
        if planes
            .windows(2)
            .any(|p| (p[1].pos - p[0].pos).dot(&normal) <= 0.)
            || planes.iter().enumerate().any(|(i, p)| {
                (p.pos - origin - step * i as f64).norm() > step.norm() * 0.001 + 1e-7
            })
        {
            return Err(Error::InvalidInput(
                "duplicate or nonuniform DICOM slice origins",
            ));
        }
        step
    } else {
        normal
            * planes[0]
                .thickness_m
                .filter(|v| *v > 0. && *v <= 1.)
                .ok_or(Error::InvalidInput(
                    "single slice requires positive declared spacing",
                ))?
    };
    let dims = [nx, ny, planes.len()];
    let mut hashes: Vec<_> = planes.into_iter().map(|p| p.hash).collect();
    hashes.sort();
    let series_uid = series_uid
        .map(str::to_owned)
        .or_else(|| series.pop_first())
        .ok_or_else(malformed)?;
    Ok(SeriesGrid {
        dimensions: dims,
        origin_m: origin.into(),
        axes_m: [x.into(), y.into(), z.into()],
        series_uid,
        frame_uid,
        source_sha256: hashes,
    })
}
