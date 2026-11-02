//! Development metadata inspection; no patient identifiers or values are printed.
use dicom_object::{OpenFileOptions, Tag};
use serde_json::json;

fn main() {
    if run().is_err() {
        eprintln!("DICOM metadata inspection failed");
        std::process::exit(1);
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args_os().nth(1).ok_or("input required")?;
    let object = OpenFileOptions::new()
        .read_until(Tag(0x7fe0, 0x0010))
        .open_file(path)?;
    let mut metadata = serde_json::Map::new();
    for name in [
        "SOPClassUID",
        "Modality",
        "ImageType",
        "ComplexImageComponent",
        "Rows",
        "Columns",
        "NumberOfFrames",
        "BitsAllocated",
        "BitsStored",
        "HighBit",
        "PixelRepresentation",
        "SamplesPerPixel",
        "PhotometricInterpretation",
        "PixelSpacing",
        "SliceThickness",
        "SpacingBetweenSlices",
        "ImagePositionPatient",
        "ImageOrientationPatient",
        "FrameTime",
        "VolumetricProperties",
    ] {
        if let Ok(element) = object.element_by_name(name) {
            metadata.insert(name.into(), json!(element.to_str()?.trim()));
        }
    }
    metadata.insert(
        "transfer_syntax".into(),
        json!(object.meta().transfer_syntax()),
    );
    for name in ["SeriesInstanceUID", "FrameOfReferenceUID", "SOPInstanceUID"] {
        let value = object
            .element_by_name(name)
            .ok()
            .and_then(|e| e.to_str().ok());
        metadata.insert(
            format!("{name}_valid_uid"),
            json!(value.as_deref().is_some_and(|s| {
                let s = s.trim();
                !s.is_empty()
                    && s.len() <= 64
                    && s.split('.')
                        .all(|p| !p.is_empty() && p.bytes().all(|b| b.is_ascii_digit()))
            })),
        );
    }
    for (name, tag) in [
        ("shared_groups", Tag(0x5200, 0x9229)),
        ("per_frame_groups", Tag(0x5200, 0x9230)),
    ] {
        if let Ok(element) = object.element(tag) {
            if let Some(items) = element.items() {
                metadata.insert(name.into(), json!(items.len()));
                if let Some(first) = items.first() {
                    metadata.insert(
                        format!("{name}_first_tags"),
                        json!(
                            first
                                .iter()
                                .map(|e| format!(
                                    "{:04x},{:04x}",
                                    e.header().tag.0,
                                    e.header().tag.1
                                ))
                                .collect::<Vec<_>>()
                        ),
                    );
                }
            }
        }
    }
    let fields = [
        "PatientName",
        "PatientID",
        "PatientBirthDate",
        "AccessionNumber",
        "InstitutionName",
        "StudyDate",
    ];
    let present: Vec<_> = fields
        .into_iter()
        .filter(|name| {
            object
                .element_by_name(name)
                .ok()
                .and_then(|e| e.to_str().ok())
                .is_some_and(|s| !s.trim().is_empty())
        })
        .collect();
    metadata.insert(
        "nonempty_identifying_or_date_tag_names_only".into(),
        json!(present),
    );
    println!("{}", serde_json::to_string_pretty(&metadata)?);
    Ok(())
}
