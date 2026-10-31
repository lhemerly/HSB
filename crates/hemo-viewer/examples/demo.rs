//! Generate a completely synthetic DICOM series and its offline viewer.
use std::{collections::BTreeMap, env, fs::OpenOptions, io::Write};

type Elements = BTreeMap<(u16, u16), Vec<u8>>;
fn put(elements: &mut Elements, tag: (u16, u16), vr: &str, value: impl AsRef<[u8]>) {
    let mut value = value.as_ref().to_vec();
    if value.len() % 2 != 0 {
        value.push(if vr == "UI" { 0 } else { b' ' });
    }
    let mut bytes = Vec::new();
    bytes.extend_from_slice(&tag.0.to_le_bytes());
    bytes.extend_from_slice(&tag.1.to_le_bytes());
    bytes.extend_from_slice(vr.as_bytes());
    if matches!(vr, "OB" | "OW" | "SQ" | "UN") {
        bytes.extend_from_slice(&[0, 0]);
        bytes.extend_from_slice(&(value.len() as u32).to_le_bytes());
    } else {
        bytes.extend_from_slice(&(value.len() as u16).to_le_bytes());
    }
    bytes.extend_from_slice(&value);
    elements.insert(tag, bytes);
}

pub fn demo_images() -> Vec<Vec<u8>> {
    (0..24)
        .map(|z| {
            let mut meta = Elements::new();
            put(&mut meta, (2, 1), "OB", [0, 1]);
            put(&mut meta, (2, 2), "UI", "1.2.840.10008.5.1.4.1.1.2");
            put(&mut meta, (2, 3), "UI", format!("1.2.3.4.{z}"));
            put(&mut meta, (2, 0x10), "UI", "1.2.840.10008.1.2.1");
            put(&mut meta, (2, 0x12), "UI", "1.2.826.0.1.3680043.10.999");
            let len = meta.values().map(Vec::len).sum::<usize>() as u32;
            put(&mut meta, (2, 0), "UL", len.to_le_bytes());
            let mut data = Elements::new();
            for (tag, vr, value) in [
                ((0x0008, 0x0016), "UI", "1.2.840.10008.5.1.4.1.1.2"),
                ((0x0008, 0x0060), "CS", "CT"),
                ((0x0010, 0x0010), "PN", "Synthetic^ViewerCanary"),
                ((0x0018, 0x0050), "DS", "1"),
                ((0x0020, 0x000e), "UI", "1.2.3.4"),
                ((0x0020, 0x0052), "UI", "1.2.3.9"),
                ((0x0020, 0x0037), "DS", "1\\0\\0\\0\\1\\0"),
                ((0x0028, 0x0004), "CS", "MONOCHROME2"),
                ((0x0028, 0x0030), "DS", "1\\1"),
                ((0x0028, 0x1052), "DS", "0"),
                ((0x0028, 0x1053), "DS", "1"),
            ] {
                put(&mut data, tag, vr, value);
            }
            put(&mut data, (0x0008, 0x0018), "UI", format!("1.2.3.4.{z}"));
            put(&mut data, (0x0020, 0x0032), "DS", format!("0\\0\\{z}"));
            for (tag, value) in [
                ((0x0028, 0x0002), 1u16),
                ((0x0028, 0x0010), 32),
                ((0x0028, 0x0011), 32),
                ((0x0028, 0x0100), 16),
                ((0x0028, 0x0101), 16),
                ((0x0028, 0x0102), 15),
                ((0x0028, 0x0103), 1),
            ] {
                put(&mut data, tag, "US", value.to_le_bytes());
            }
            let mut pixels = Vec::new();
            for y in 0..32 {
                for x in 0..32 {
                    let dx = (x as f64 - 15.5) / 11.;
                    let dy = (y as f64 - 15.5) / 10.;
                    let dz = (z as f64 - 11.5) / 9.;
                    let value: i16 = if dx * dx + dy * dy + dz * dz < 1. {
                        250
                    } else {
                        -900
                    };
                    pixels.extend_from_slice(&value.to_le_bytes());
                }
            }
            put(&mut data, (0x7fe0, 0x0010), "OW", pixels);
            let mut file = vec![0u8; 128];
            file.extend_from_slice(b"DICM");
            for element in meta.values().chain(data.values()) {
                file.extend_from_slice(element);
            }
            file
        })
        .collect()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = env::args_os()
        .nth(1)
        .ok_or("usage: cargo run -p hemo-viewer --example demo -- NEW_DEMO.html")?;
    let images = demo_images();
    let refs: Vec<_> = images.iter().map(Vec::as_slice).collect();
    let html = hemo_viewer::render(&refs, hemo_io::Limits::default())?;
    OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(path)?
        .write_all(html.as_bytes())?;
    eprintln!("Wrote a synthetic demo viewer; no patient data was used.");
    Ok(())
}
