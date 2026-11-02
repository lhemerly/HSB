//! Bounded, local discovery of CT and MR DICOM series in a directory tree.
use dicom_object::{DefaultDicomObject, OpenFileOptions, Tag};
use hemo_io::Limits;
use hemo_io::dicom::{CardiacPhase, TimingPolicy, nominal_cardiac_phase};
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
    /// Exact classic-image timing attributes; not inferred cardiac phase labels.
    pub temporal_position: Option<u32>,
    pub trigger_time_ms: Option<f64>,
    pub cardiac_phase: Option<CardiacPhase>,
    pub trigger_time_range_ms: Option<[f64; 2]>,
    pub nominal_interval_range_ms: Option<[f64; 2]>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Timing {
    position: Option<u32>,
    trigger_ms: Option<f64>,
    phase: Option<CardiacPhase>,
}
struct GroupTiming {
    key: Timing,
    /// Original trigger time and nominal interval, before bin association.
    cycle: Option<[f64; 2]>,
}

fn timing(object: &DefaultDicomObject) -> Result<Timing, Box<dyn std::error::Error>> {
    let frames = object
        .element_by_name("NumberOfFrames")
        .ok()
        .map(|e| e.to_int::<u32>())
        .transpose()?
        .unwrap_or(1);
    if frames == 0 {
        return Err("invalid DICOM frame count".into());
    }
    if frames > 1 {
        return Ok(Timing::default());
    }
    let position = object
        .element(Tag(0x0020, 0x0100))
        .ok()
        .map(|e| e.to_str())
        .transpose()?;
    if position.as_deref().is_some_and(|s| s.trim().len() > 12) {
        return Err("invalid temporal position length".into());
    }
    let position = position.map(|s| s.trim().parse::<i32>()).transpose()?;
    if position.is_some_and(|n| n <= 0) {
        return Err("invalid temporal position".into());
    }
    let trigger = object
        .element(Tag(0x0018, 0x1060))
        .ok()
        .map(|e| e.to_str())
        .transpose()?;
    if trigger.as_deref().is_some_and(|s| s.trim().len() > 16) {
        return Err("invalid trigger time length".into());
    }
    let trigger_ms = trigger
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::parse::<f64>)
        .transpose()?;
    if trigger_ms.is_some_and(|n| !n.is_finite()) {
        return Err("invalid trigger time".into());
    }
    Ok(Timing {
        position: position.map(|n| n as u32),
        trigger_ms: trigger_ms.map(|n| if n == 0. { 0. } else { n }),
        phase: None,
    })
}

fn grouping_timing(
    object: &DefaultDicomObject,
    policy: TimingPolicy,
) -> Result<GroupTiming, Box<dyn std::error::Error>> {
    let mut time = timing(object)?;
    if policy == TimingPolicy::Exact {
        return Ok(GroupTiming {
            key: time,
            cycle: None,
        });
    }
    let frames = object
        .element_by_name("NumberOfFrames")
        .ok()
        .map(|e| e.to_int::<u32>())
        .transpose()?
        .unwrap_or(1);
    if frames != 1
        || object.element(Tag(0x5200, 0x9229)).is_ok()
        || object.element(Tag(0x5200, 0x9230)).is_ok()
        || object.element_by_name("Modality")?.to_str()?.trim() != "MR"
    {
        return Err("nominal cycle bins require classic single-frame MR".into());
    }
    let integer = |tag| -> Result<u32, Box<dyn std::error::Error>> {
        let value = object.element(tag)?.to_str()?;
        if value.trim().len() > 12 {
            return Err("invalid cardiac integer length".into());
        }
        let n = value.trim().parse::<i32>()?;
        if n <= 0 {
            return Err("invalid cardiac integer".into());
        }
        Ok(n as u32)
    };
    let trigger = time.trigger_ms.ok_or("cardiac trigger time required")?;
    let nominal = f64::from(integer(Tag(0x0018, 0x1062))?);
    let phase = nominal_cardiac_phase(trigger, nominal, integer(Tag(0x0018, 0x1090))?)?;
    if time
        .position
        .is_some_and(|position| position != phase.index)
    {
        return Err("source temporal position contradicts nominal cardiac phase".into());
    }
    time.trigger_ms = None;
    time.phase = Some(phase);
    Ok(GroupTiming {
        key: time,
        cycle: Some([trigger, nominal]),
    })
}

fn group_code(uid: &str, time: Timing) -> String {
    if time == Timing::default() {
        return series_code(uid);
    }
    let mut hash = Sha256::new();
    if time.phase.is_some() {
        hash.update(b"heart-dicom-nominal-cycle-bin-v1\0");
    } else {
        hash.update(b"heart-dicom-temporal-group-v1\0");
    }
    hash.update((uid.len() as u64).to_le_bytes());
    hash.update(uid.as_bytes());
    hash.update([u8::from(time.position.is_some())]);
    hash.update(time.position.unwrap_or(0).to_le_bytes());
    hash.update([u8::from(time.trigger_ms.is_some())]);
    hash.update(time.trigger_ms.unwrap_or(0.).to_bits().to_le_bytes());
    if let Some(phase) = time.phase {
        hash.update(phase.index.to_le_bytes());
        hash.update(phase.count.to_le_bytes());
    }
    hash.finalize()[..8]
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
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

/// Untimed identifiers are stable for a Series Instance UID, but remain linkable
/// metadata and do not constitute de-identification.
fn series_code(uid: &str) -> String {
    let digest = Sha256::digest(uid.as_bytes());
    digest[..8]
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

pub fn has_series_code(bytes: &[u8], expected: &str) -> Result<bool, Box<dyn std::error::Error>> {
    has_series_code_with_policy(bytes, expected, TimingPolicy::Exact)
}

pub fn has_series_code_with_policy(
    bytes: &[u8],
    expected: &str,
    policy: TimingPolicy,
) -> Result<bool, Box<dyn std::error::Error>> {
    let object = OpenFileOptions::new()
        .read_until(Tag(0x7fe0, 0x0010))
        .from_reader(Cursor::new(bytes))
        .map_err(|_| "could not recheck DICOM series identifier")?;
    let uid = object
        .element_by_name("SeriesInstanceUID")
        .map_err(|_| "missing DICOM series identifier")?
        .to_str()
        .map_err(|_| "invalid DICOM series identifier")?;
    // Legacy UID-only identifiers are not evidence of a selected time point.
    Ok(
        (policy == TimingPolicy::Exact && series_code(uid.trim()) == expected)
            || group_code(uid.trim(), grouping_timing(&object, policy)?.key) == expected,
    )
}

pub fn discover(root: &Path, limits: Limits) -> Result<Vec<Series>, Box<dyn std::error::Error>> {
    discover_with_policy(root, limits, TimingPolicy::Exact)
}

pub fn discover_with_policy(
    root: &Path,
    limits: Limits,
    policy: TimingPolicy,
) -> Result<Vec<Series>, Box<dyn std::error::Error>> {
    if !root.is_dir() {
        return Err("series discovery requires a directory".into());
    }
    let mut pending = vec![root.to_owned()];
    let mut count = 0usize;
    let mut series: BTreeMap<String, (String, Timing, Series)> = BTreeMap::new();
    let mut cardiac_counts = BTreeMap::new();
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
            let GroupTiming { key: time, cycle } = grouping_timing(&object, policy)?;
            if let Some(phase) = time.phase {
                let count = cardiac_counts.entry(uid.to_owned()).or_insert(phase.count);
                if *count != phase.count {
                    return Err("inconsistent cardiac image count within series".into());
                }
            }
            let code = group_code(uid, time);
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
                    time,
                    Series {
                        code,
                        modality,
                        matrix,
                        files: Vec::new(),
                        temporal_position: time.position,
                        trigger_time_ms: time.trigger_ms,
                        cardiac_phase: time.phase,
                        trigger_time_range_ms: None,
                        nominal_interval_range_ms: None,
                    },
                )
            });
            if group.0 != uid || group.1 != time {
                return Err("series code collision; select files explicitly".into());
            }
            if group.2.modality != modality {
                return Err("one series contains inconsistent modalities".into());
            }
            if group.2.matrix != matrix {
                group.2.matrix = None;
            }
            if let Some([trigger, nominal]) = cycle {
                let update = |range: &mut Option<[f64; 2]>, value: f64| {
                    if let Some([min, max]) = range {
                        *min = min.min(value);
                        *max = max.max(value);
                    } else {
                        *range = Some([value, value]);
                    }
                };
                update(&mut group.2.trigger_time_range_ms, trigger);
                update(&mut group.2.nominal_interval_range_ms, nominal);
                group.2.trigger_time_ms = group
                    .2
                    .trigger_time_range_ms
                    .and_then(|[min, max]| (min == max).then_some(min));
            }
            group.2.files.push(path);
        }
    }
    let mut result: Vec<_> = series.into_values().map(|(_, _, group)| group).collect();
    for group in &mut result {
        group.files.sort();
    }
    result.sort_by(|a, b| {
        a.cardiac_phase
            .map(|p| (p.count, p.index))
            .cmp(&b.cardiac_phase.map(|p| (p.count, p.index)))
            .then_with(|| {
                a.temporal_position
                    .cmp(&b.temporal_position)
                    .then_with(|| match (a.trigger_time_ms, b.trigger_time_ms) {
                        (Some(a), Some(b)) => a.total_cmp(&b),
                        (None, Some(_)) => std::cmp::Ordering::Less,
                        (Some(_), None) => std::cmp::Ordering::Greater,
                        (None, None) => std::cmp::Ordering::Equal,
                    })
                    .then_with(|| a.code.cmp(&b.code))
            })
    });
    Ok(result)
}
