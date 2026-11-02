use hemo_io::Limits;
use hemo_io::dicom::{DicomSeriesParser, NativeDicomParser, TimingPolicy};
use std::{
    env,
    fs::{self, File, OpenOptions},
    io::{self, BufWriter, Read, Write},
    path::{Path, PathBuf},
};
use zeroize::Zeroizing;

fn usage() -> ! {
    eprintln!("{}", help());
    std::process::exit(2)
}

fn help() -> &'static str {
    "Usage:\n  hemo-viewer --demo --output NEW_VIEWER.html\n  hemo-viewer --demo-labelmap --output NEW_LABEL.nrrd\n  hemo-viewer --list DICOM_DIRECTORY\n  hemo-viewer --series CODE [--export-nrrd] --output NEW_FILE DICOM_DIRECTORY\n  hemo-viewer [--export-nrrd] --output NEW_FILE DICOM_FILE_OR_DIRECTORY [...]\n  hemo-viewer segment --help\n  hemo-viewer list-labels --help\n  hemo-viewer import-labelmap --help\n  hemo-viewer mesh-mask --help\n  hemo-viewer --help | --version\nImage commands accept a leading --cine-grouping exact-timing|nominal-cardiac-cycle-bins.\nGenerated files contain image data. This research viewer is not for clinical use."
}

#[derive(Clone, Copy)]
enum OutputKind {
    Viewer,
    Nrrd,
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1);
    let mut first = args.next().unwrap_or_else(|| usage());
    let mut timing_policy = TimingPolicy::Exact;
    if first == "--cine-grouping" {
        timing_policy = match args.next().as_deref().and_then(std::ffi::OsStr::to_str) {
            Some("exact-timing") => TimingPolicy::Exact,
            Some("nominal-cardiac-cycle-bins") => TimingPolicy::NominalCardiacCycleBins,
            _ => {
                return Err(
                    "cine grouping must be exact-timing or nominal-cardiac-cycle-bins".into(),
                );
            }
        };
        first = args.next().unwrap_or_else(|| usage());
        if !["--list", "--series", "--export-nrrd", "--output"]
            .iter()
            .any(|value| first == *value)
        {
            return Err("cine grouping applies to image discovery, preview and NRRD export".into());
        }
    }
    if first == "segment" {
        return segment::run(&args.collect::<Vec<_>>());
    }
    if first == "import-labelmap" {
        return labelmap::run(&args.collect::<Vec<_>>());
    }
    if first == "mesh-mask" {
        return mask_mesh::run(&args.collect::<Vec<_>>());
    }
    if first == "list-labels" {
        return labelmap::list(&args.collect::<Vec<_>>());
    }
    if first == "--help" || first == "-h" {
        if args.next().is_some() {
            usage();
        }
        println!("{}", help());
        return Ok(());
    }
    if first == "--version" {
        if args.next().is_some() {
            usage();
        }
        println!("hemo-viewer {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if first == "--demo-labelmap" {
        if args.next().as_deref() != Some(std::ffi::OsStr::new("--output")) {
            usage();
        }
        let output = PathBuf::from(args.next().unwrap_or_else(|| usage()));
        if args.next().is_some() {
            usage();
        }
        let images = hemo_viewer::demo::demo_images();
        let slices: Vec<_> = images.iter().map(Vec::as_slice).collect();
        let volume = NativeDicomParser.parse_series(&slices, Limits::default())?;
        let mask = Zeroizing::new(
            volume
                .voxels()
                .iter()
                .map(|v| u8::from(*v == 250.0))
                .collect::<Vec<_>>(),
        );
        let data = Zeroizing::new(segment::mask_nrrd(volume.scalar_grid()?.geometry(), &mask)?);
        write_new(&output, &data)?;
        eprintln!(
            "Saved {}. This labelmap contains synthetic data only. Research use only.",
            output.display()
        );
        return Ok(());
    }
    if first == "--demo" {
        if args.next().as_deref() != Some(std::ffi::OsStr::new("--output")) {
            usage();
        }
        let output = PathBuf::from(args.next().unwrap_or_else(|| usage()));
        if args.next().is_some() {
            usage();
        }
        let images = hemo_viewer::demo::demo_images();
        let slices: Vec<_> = images.iter().map(Vec::as_slice).collect();
        let html = hemo_viewer::render(&slices, Limits::default())?;
        write_new(&output, html.as_bytes())?;
        eprintln!(
            "Saved {}. This demo contains synthetic data only. Research use only.",
            output.display()
        );
        return Ok(());
    }
    if first == "--list" {
        let directory = args.next().unwrap_or_else(|| usage());
        if args.next().is_some() {
            usage();
        }
        let series = discover::discover_with_policy(
            Path::new(&directory),
            Limits::default(),
            timing_policy,
        )?;
        if series.is_empty() {
            return Err("no CT or MR DICOM series found".into());
        }
        println!(
            "CODE              MODALITY  FILES  MATRIX  TEMPORAL  TRIGGER_MS  NOMINAL_PHASE  RR_RANGE_MS"
        );
        for group in series {
            let matrix = group
                .matrix
                .map(|(w, h)| format!("{w}x{h}"))
                .unwrap_or_else(|| "unknown or varying".to_owned());
            println!(
                "{}  {:8}  {:5}  {}  {}  {}  {}  {}",
                group.code,
                group.modality,
                group.files.len(),
                matrix,
                group
                    .temporal_position
                    .map(|n| n.to_string())
                    .unwrap_or_else(|| "-".into()),
                group
                    .trigger_time_ms
                    .map(|n| n.to_string())
                    .unwrap_or_else(|| group
                        .trigger_time_range_ms
                        .map(|[min, max]| format!("{min}..{max}"))
                        .unwrap_or_else(|| "-".into())),
                group
                    .cardiac_phase
                    .map(|p| format!("{}/{}", p.index, p.count))
                    .unwrap_or_else(|| "-".into()),
                group
                    .nominal_interval_range_ms
                    .map(|[min, max]| format!("{min}..{max}"))
                    .unwrap_or_else(|| "-".into())
            );
        }
        return Ok(());
    }
    if first == "--series" {
        let code = args.next().unwrap_or_else(|| usage());
        let code = code.to_str().ok_or("invalid series code")?;
        if code.len() != 16
            || !code
                .bytes()
                .all(|c| c.is_ascii_hexdigit() && !c.is_ascii_uppercase())
        {
            return Err("series code must be the 16-character lowercase code from --list".into());
        }
        let next = args.next().unwrap_or_else(|| usage());
        let kind = if next == "--export-nrrd" {
            if args.next().as_deref() != Some(std::ffi::OsStr::new("--output")) {
                usage();
            }
            OutputKind::Nrrd
        } else if next == "--output" {
            OutputKind::Viewer
        } else {
            usage()
        };
        let output = PathBuf::from(args.next().unwrap_or_else(|| usage()));
        let directory = args.next().unwrap_or_else(|| usage());
        if args.next().is_some() {
            usage();
        }
        let series = discover::discover_with_policy(
            Path::new(&directory),
            Limits::default(),
            timing_policy,
        )?;
        let selected = series
            .into_iter()
            .find(|item| item.code == code)
            .ok_or("series code not found; list the directory again")?;
        let paths = selected
            .files
            .into_iter()
            .map(|path| (path, false))
            .collect();
        return render_paths_with_policy(&output, paths, Some(code), kind, timing_policy);
    }
    let kind = if first == "--export-nrrd" {
        if args.next().as_deref() != Some(std::ffi::OsStr::new("--output")) {
            usage();
        }
        OutputKind::Nrrd
    } else if first == "--output" {
        OutputKind::Viewer
    } else {
        usage()
    };
    let output = PathBuf::from(args.next().unwrap_or_else(|| usage()));
    let mut paths = Vec::new();
    for arg in args {
        let path = PathBuf::from(arg);
        if path.is_dir() {
            for entry in fs::read_dir(path)? {
                let entry = entry?;
                if entry.file_type()?.is_file() {
                    paths.push((entry.path(), true));
                    if paths.len() > 10_000 {
                        return Err("too many input files".into());
                    }
                }
            }
        } else {
            paths.push((path, false));
        }
    }
    if paths.is_empty() {
        usage();
    }
    paths.sort();
    if paths.len() > 10_000 {
        return Err("too many input files".into());
    }
    render_paths_with_policy(&output, paths, None, kind, timing_policy)
}

fn render_paths_with_policy(
    output: &Path,
    paths: Vec<(PathBuf, bool)>,
    selected_code: Option<&str>,
    kind: OutputKind,
    timing_policy: TimingPolicy,
) -> Result<(), Box<dyn std::error::Error>> {
    let limits = Limits::default();
    let instances = load_paths_with_policy(&paths, selected_code, limits, timing_policy)?;
    let slices: Vec<_> = instances.iter().map(|v| v.as_slice()).collect();
    match kind {
        OutputKind::Viewer => {
            let html = if timing_policy == TimingPolicy::Exact {
                hemo_viewer::render(&slices, limits)?
            } else {
                let volume = NativeDicomParser.parse_series_with_timing_policy(
                    &slices,
                    limits,
                    timing_policy,
                )?;
                hemo_viewer::render_volume(&volume)?
            };
            write_new(output, html.as_bytes())?;
        }
        OutputKind::Nrrd => {
            let volume = NativeDicomParser.parse_series_with_timing_policy(
                &slices,
                limits,
                timing_policy,
            )?;
            if !volume.biped_patient_coordinates() {
                return Err("NRRD LPS export requires BIPED patient coordinates".into());
            }
            write_new_with(output, |file| {
                let mut writer = BufWriter::new(file);
                hemo_viewer::nrrd::write_nrrd(&volume, &mut writer)?;
                writer.flush()
            })?;
        }
    }
    eprintln!(
        "Saved {}. The file contains image data; store and share it accordingly. Research use only.",
        output.display()
    );
    Ok(())
}

fn load_paths(
    paths: &[(PathBuf, bool)],
    selected_code: Option<&str>,
    limits: Limits,
) -> Result<Vec<Zeroizing<Vec<u8>>>, Box<dyn std::error::Error>> {
    load_paths_with_policy(paths, selected_code, limits, TimingPolicy::Exact)
}

fn load_paths_with_policy(
    paths: &[(PathBuf, bool)],
    selected_code: Option<&str>,
    limits: Limits,
    timing_policy: TimingPolicy,
) -> Result<Vec<Zeroizing<Vec<u8>>>, Box<dyn std::error::Error>> {
    let mut total = 0usize;
    let mut instances = Vec::with_capacity(paths.len());
    for (path, from_directory) in paths {
        if *from_directory {
            let mut header = [0u8; 132];
            let mut file = File::open(path)?;
            if file.read_exact(&mut header).is_err() || &header[128..] != b"DICM" {
                continue;
            }
        }
        let size = usize::try_from(fs::metadata(path)?.len())?;
        total = total.checked_add(size).ok_or("input size overflow")?;
        if total > limits.input_bytes {
            return Err("input series exceeds byte limit".into());
        }
        let file = Zeroizing::new(fs::read(path)?);
        if file.len() != size {
            return Err("input file changed while reading".into());
        }
        if let Some(code) = selected_code
            && !discover::has_series_code_with_policy(&file, code, timing_policy)?
        {
            return Err("selected DICOM series changed while reading; list again".into());
        }
        instances.push(file);
    }
    if instances.is_empty() {
        return Err("no DICOM Part 10 files found".into());
    }
    Ok(instances)
}

fn write_new(path: &Path, bytes: &[u8]) -> io::Result<()> {
    write_new_with(path, |file| file.write_all(bytes))
}

fn write_new_with(path: &Path, write: impl FnOnce(&mut File) -> io::Result<()>) -> io::Result<()> {
    let mut options = OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    let mut file = options.open(path)?;
    if let Err(error) = write(&mut file).and_then(|_| file.flush()) {
        drop(file);
        let _ = fs::remove_file(path);
        return Err(error);
    }
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("Viewer could not be created: {error}");
        std::process::exit(1);
    }
}
use hemo_viewer::discovery as discover;
mod labelmap;
mod mask_mesh;
mod segment;

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn partial_export_is_removed_after_write_failure() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("partial.nrrd");
        let result = write_new_with(&path, |file| {
            file.write_all(b"partial")?;
            Err(io::Error::other("simulated write failure"))
        });
        assert!(result.is_err());
        assert!(!path.exists());
    }
}
