//! Generate a completely synthetic DICOM series and its offline viewer.
use std::{env, fs::OpenOptions, io::Write};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = env::args_os()
        .nth(1)
        .ok_or("usage: cargo run -p hemo-viewer --example demo -- NEW_DEMO.html")?;
    let images = hemo_viewer::demo::demo_images();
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
