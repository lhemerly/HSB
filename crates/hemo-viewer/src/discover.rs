//! Bounded, local discovery of CT and MR DICOM series in a directory tree.
use dicom_object::{OpenFileOptions, Tag};
use hemo_io::Limits;
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeMap,
    fs,
    io::{Cursor, Read},
    path::{Path, PathBuf},
};

const MAX_ENTRIES: usize = 10_000;

pub struct Series {
    pub code: String,
    pub modality: &'static str,
    pub matrix: Option<(u32, u32)>,
    pub files: Vec<PathBuf>,
}

/// Multi-frame objects are selected individually by the exam service. Exported
/// anatomical and phase objects can share a Series Instance UID.
pub fn frame_count(path: &Path, limits: Limits) -> Result<u32, Box<dyn std::error::Error>> {
    if fs::metadata(path)?.len() > limits.input_bytes as u64 {
        return Err("DICOM file exceeds input byte limit".into());
    }
    let object = OpenFileOptions::new()
        .read_until(Tag(0x7fe0, 0x0010))
        .open_file(path)?;
    let count = object
        .element_by_name("NumberOfFrames")
        .ok()
        .map(|e| e.to_int::<u32>())
        .transpose()?
        .unwrap_or(1);
    if count == 0 {
        return Err("invalid DICOM frame count".into());
    }
    Ok(count)
}

/// Identifiers are stable for a Series Instance UID, but are still linkable
/// metadata and do not constitute de-identification.
fn series_code(uid: &str) -> String {
    let digest = Sha256::digest(uid.as_bytes());
    digest[..8]
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

pub fn has_series_code(bytes: &[u8], expected: &str) -> Result<bool, Box<dyn std::error::Error>> {
    let object = OpenFileOptions::new()
        .read_until(Tag(0x0020, 0x0010))
        .from_reader(Cursor::new(bytes))
        .map_err(|_| "could not recheck DICOM series identifier")?;
    let uid = object
        .element_by_name("SeriesInstanceUID")
        .map_err(|_| "missing DICOM series identifier")?
        .to_str()
        .map_err(|_| "invalid DICOM series identifier")?;
    Ok(series_code(uid.trim()) == expected)
}

pub fn discover(root: &Path, limits: Limits) -> Result<Vec<Series>, Box<dyn std::error::Error>> {
    if !root.is_dir() {
        return Err("series discovery requires a directory".into());
    }
    let mut pending = vec![root.to_owned()];
    let mut count = 0usize;
    let mut series: BTreeMap<String, (String, Series)> = BTreeMap::new();
    while let Some(directory) = pending.pop() {
        for entry in fs::read_dir(directory)? {
            let entry = entry?;
            count += 1;
            if count > MAX_ENTRIES {
                return Err("directory contains too many entries (limit 10000)".into());
            }
            let file_type = entry.file_type()?;
            if file_type.is_dir() {
                pending.push(entry.path());
                continue;
            }
            // Do not follow symlinks found inside the directory tree.
            if !file_type.is_file() {
                continue;
            }
            let path = entry.path();
            let mut file = fs::File::open(&path)?;
            let mut header = [0; 132];
            match file.read_exact(&mut header) {
                Ok(()) => (),
                Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => continue,
                Err(e) => return Err(e.into()),
            }
            if &header[128..] != b"DICM" {
                continue;
            }
            if file.metadata()?.len() > limits.input_bytes as u64 {
                return Err("DICOM file exceeds input byte limit".into());
            }
            let object = OpenFileOptions::new()
                .read_until(Tag(0x7fe0, 0x0010))
                .open_file(&path)
                .map_err(|_| "could not read DICOM metadata during series discovery")?;
            let modality = match object
                .element_by_name("Modality")
                .ok()
                .and_then(|v| v.to_str().ok())
                .as_deref()
                .map(str::trim)
            {
                Some("CT") => "CT",
                Some("MR") => "MR",
                _ => continue,
            };
            let uid = object
                .element_by_name("SeriesInstanceUID")
                .map_err(|_| "CT or MR file is missing its series identifier")?
                .to_str()
                .map_err(|_| "invalid DICOM series identifier")?;
            let uid = uid.trim();
            if uid.is_empty()
                || uid.len() > 64
                || !uid.split('.').all(|component| {
                    !component.is_empty() && component.bytes().all(|b| b.is_ascii_digit())
                })
            {
                return Err("invalid DICOM series identifier".into());
            }
            let code = series_code(uid);
            let matrix = object
                .element_by_name("Columns")
                .ok()
                .and_then(|v| v.to_int::<u32>().ok())
                .zip(
                    object
                        .element_by_name("Rows")
                        .ok()
                        .and_then(|v| v.to_int::<u32>().ok()),
                );
            let group = series.entry(code.clone()).or_insert_with(|| {
                (
                    uid.to_owned(),
                    Series {
                        code,
                        modality,
                        matrix,
                        files: Vec::new(),
                    },
                )
            });
            if group.0 != uid {
                return Err("series code collision; select files explicitly".into());
            }
            if group.1.modality != modality {
                return Err("one series contains inconsistent modalities".into());
            }
            if group.1.matrix != matrix {
                group.1.matrix = None;
            }
            group.1.files.push(path);
        }
    }
    let mut result: Vec<_> = series.into_values().map(|(_, group)| group).collect();
    for group in &mut result {
        group.files.sort();
    }
    Ok(result)
}
