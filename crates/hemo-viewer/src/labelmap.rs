//! Import a 3D scalar NRRD labelmap onto an exactly matched DICOM grid.
use super::*;
use hemo_viewer::labelmap::import_volume;
pub(super) use hemo_viewer::labelmap::read_map;
use serde_json::json;
use std::{
    collections::{BTreeMap, HashMap},
    ffi::OsString,
};

const HELP: &str = "Usage:\n  hemo-viewer import-labelmap --input DICOM_DIRECTORY --series CODE --labelmap LABEL.nrrd --label POSITIVE_INTEGER --labelmap-scale-to-m NUMBER --output NEW_DIRECTORY\n  hemo-viewer import-labelmap --demo --labelmap LABEL.nrrd --label POSITIVE_INTEGER --labelmap-scale-to-m NUMBER --output NEW_DIRECTORY\nImports one scalar label from a 3D NRRD whose complete grid matches the DICOM. Research use only.";

pub fn list(args: &[OsString]) -> Result<(), Box<dyn std::error::Error>> {
    if args.len() == 1 && args[0] == "--help" {
        println!(
            "Usage: hemo-viewer list-labels LABEL.nrrd --labelmap-scale-to-m NUMBER\nLists numeric label values and voxel counts, without inferring anatomy."
        );
        return Ok(());
    }
    if args.len() != 3 || args[1] != "--labelmap-scale-to-m" {
        return Err(
            "usage: hemo-viewer list-labels LABEL.nrrd --labelmap-scale-to-m NUMBER".into(),
        );
    }
    let scale: f64 = args[2].to_str().ok_or("invalid labelmap scale")?.parse()?;
    let (bytes, map) = read_map(Path::new(&args[0]), scale, Limits::default())?;
    let mut counts = BTreeMap::<i64, usize>::new();
    for i in 0..map.dims[0] * map.dims[1] * map.dims[2] {
        *counts.entry(map.value(i)).or_default() += 1;
        if counts.len() > 1024 {
            return Err("too many distinct label values".into());
        }
    }
    println!("SHA256 {}\nLABEL  VOXELS", segment::sha(&bytes));
    for (label, count) in counts {
        println!("{label:5}  {count}");
    }
    Ok(())
}

pub fn run(args: &[OsString]) -> Result<(), Box<dyn std::error::Error>> {
    if args.len() == 1 && args[0] == "--help" {
        println!("{HELP}");
        return Ok(());
    }
    let mut it = args.iter();
    let mut opts = HashMap::new();
    let mut demo = false;
    while let Some(arg) = it.next() {
        let key = arg.to_str().ok_or("invalid option")?;
        if key == "--demo" {
            if demo {
                return Err("duplicate demo".into());
            }
            demo = true;
        } else {
            let value = it.next().ok_or("missing option value")?;
            if opts.insert(key, value).is_some() {
                return Err("duplicate option".into());
            }
        }
    }
    let keys = ["--labelmap", "--label", "--labelmap-scale-to-m", "--output"];
    if !keys.iter().all(|k| opts.contains_key(k))
        || (demo && opts.len() != 4)
        || (!demo
            && (opts.len() != 6 || !opts.contains_key("--input") || !opts.contains_key("--series")))
    {
        return Err(HELP.into());
    }
    let label: u32 = opts["--label"].to_str().ok_or("invalid label")?.parse()?;
    if label == 0 {
        return Err("label must be positive".into());
    }
    let scale: f64 = opts["--labelmap-scale-to-m"]
        .to_str()
        .ok_or("invalid labelmap scale")?
        .parse()?;
    let limits = Limits::default();
    let (label_bytes, map) = read_map(Path::new(opts["--labelmap"]), scale, limits)?;
    let instances = if demo {
        hemo_viewer::demo::demo_images()
            .into_iter()
            .map(Zeroizing::new)
            .collect()
    } else {
        let code = opts["--series"].to_str().ok_or("invalid series code")?;
        let selected = discover::discover(Path::new(opts["--input"]), limits)?
            .into_iter()
            .find(|x| x.code == code)
            .ok_or("series code not found")?;
        let paths: Vec<_> = selected.files.into_iter().map(|p| (p, false)).collect();
        load_paths(&paths, Some(code), limits)?
    };
    let slices: Vec<_> = instances.iter().map(|v| v.as_slice()).collect();
    let volume = NativeDicomParser.parse_series(&slices, limits)?;
    let imported = import_volume(&volume, &map, label)?;
    let mut report = imported.report;
    report["input"]["kind"] = json!(if demo {
        "synthetic demo"
    } else {
        "caller-selected DICOM series"
    });
    report["input"]["file_count"] = json!(instances.len());
    report["input"]["content_set_sha256"] = json!(segment::source_digest(&instances));
    report["labelmap_sha256"] = json!(segment::sha(&label_bytes));
    report["labelmap_scale_to_m"] = json!(scale);
    let output = Path::new(opts["--output"]);
    segment::create_private_dir(output)?;
    write_new(&output.join("mask.nrrd"), &imported.mask_nrrd)?;
    write_new(&output.join("surface.vtp"), &imported.surface_vtp)?;
    write_new(
        &output.join("import.json"),
        &serde_json::to_vec_pretty(&report)?,
    )?;
    eprintln!(
        "Saved {}. Outputs contain image-derived data; research use only.",
        output.display()
    );
    Ok(())
}
