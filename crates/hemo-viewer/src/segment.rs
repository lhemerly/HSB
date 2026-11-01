//! Explicit seeded segmentation. Outputs are research data, not clinical models.
use super::*;
use hemo_geom::segmentation::{
    Connectivity, ExtractionLimits, GridGeometry, IsoOptions, MarchingTetrahedra, ScalarGrid,
    SeededThreshold, SurfaceExtractor, ThresholdOptions, VolumeSegmenter,
};
use hemo_io::export::{
    BufferVisualizationExporter, Compression, ExportFormat, ExportOptions, VertexFields,
    VisualizationExporter,
};
use serde::Deserialize;
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{collections::HashMap, ffi::OsString};

const MAX_ROI: usize = 2_000_000;
const HELP: &str = "Usage:\n  hemo-viewer segment --input DICOM_DIRECTORY --series CODE --config CONFIG.json --output NEW_DIRECTORY\n  hemo-viewer segment --demo --config CONFIG.json --output NEW_DIRECTORY\nThe caller supplies a voxel ROI, seed and threshold. Outputs contain image-derived data and are not for clinical use.";

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    schema: String,
    roi_min: [usize; 3],
    roi_max: [usize; 3],
    seed: [usize; 3],
    threshold_low: f32,
    threshold_high: f32,
    max_selected_voxels: usize,
}

pub(super) fn sha(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

pub(super) fn source_digest(instances: &[Zeroizing<Vec<u8>>]) -> String {
    let mut hashes: Vec<_> = instances
        .iter()
        .map(|v| Sha256::digest(v.as_slice()))
        .collect();
    hashes.sort_unstable();
    let mut h = Sha256::new();
    h.update(b"heart-dicom-content-set-v1\0");
    h.update((hashes.len() as u64).to_le_bytes());
    for hash in hashes {
        h.update(hash);
    }
    format!("{:x}", h.finalize())
}

pub(super) fn mask_nrrd(geometry: &GridGeometry, values: &[u8]) -> io::Result<Vec<u8>> {
    let dims = geometry.dimensions();
    if values.len() != geometry.voxel_count() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "mask dimensions",
        ));
    }
    let origin = geometry.origin_m();
    let vector = |v: [f64; 3]| {
        format!(
            "({:.17e},{:.17e},{:.17e})",
            v[0] * 1000.0,
            v[1] * 1000.0,
            v[2] * 1000.0
        )
    };
    let axes = geometry.axes_m().map(|v| vector([v.x, v.y, v.z]));
    let mut data = format!("NRRD0005\ntype: uchar\ndimension: 3\nspace: left-posterior-superior\nsizes: {} {} {}\nspace directions: {} {} {}\nkinds: domain domain domain\nspace units: \"mm\" \"mm\" \"mm\"\nencoding: raw\nspace origin: {}\n\n",dims[0],dims[1],dims[2],axes[0],axes[1],axes[2],vector([origin.x,origin.y,origin.z])).into_bytes();
    data.extend_from_slice(values);
    Ok(data)
}

pub(super) fn create_private_dir(path: &Path) -> io::Result<()> {
    let mut dir = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        dir.mode(0o700);
    }
    dir.create(path)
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
                return Err("duplicate demo option".into());
            }
            demo = true;
        } else {
            let val = it.next().ok_or("missing option value")?;
            if opts.insert(key, val).is_some() {
                return Err("duplicate option".into());
            }
        }
    }
    if !opts.contains_key("--config")
        || !opts.contains_key("--output")
        || (demo && opts.len() != 2)
        || (!demo
            && (opts.len() != 4 || !opts.contains_key("--input") || !opts.contains_key("--series")))
    {
        return Err(HELP.into());
    }
    let config_path = Path::new(opts["--config"]);
    let file = File::open(config_path)?;
    if !file.metadata()?.is_file() {
        return Err("config must be a regular file".into());
    }
    let mut raw = Vec::new();
    file.take(65_537).read_to_end(&mut raw)?;
    if raw.len() > 65_536 {
        return Err("config size limit".into());
    }
    let config: Config = serde_json::from_slice(&raw)?;
    if config.schema != "heart-seeded-segmentation-v1"
        || !config.threshold_low.is_finite()
        || !config.threshold_high.is_finite()
        || config.threshold_low > config.threshold_high
    {
        return Err("invalid segmentation configuration".into());
    }
    let limits = Limits::default();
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
    let source_hash = source_digest(&instances);
    let slices: Vec<_> = instances.iter().map(|v| v.as_slice()).collect();
    let volume = NativeDicomParser.parse_series(&slices, limits)?;
    if !volume.biped_patient_coordinates() {
        return Err("segmentation requires BIPED patient coordinates".into());
    }
    let dims = volume.dimensions();
    let mut roi = [0usize; 3];
    for axis in 0..3 {
        if config.roi_min[axis] > config.roi_max[axis]
            || config.roi_max[axis] >= dims[axis]
            || config.seed[axis] < config.roi_min[axis]
            || config.seed[axis] > config.roi_max[axis]
        {
            return Err("invalid ROI or seed indices".into());
        }
        roi[axis] = config.roi_max[axis] - config.roi_min[axis] + 1;
        if roi[axis] < 3 {
            return Err("ROI dimensions must each be at least 3 voxels".into());
        }
    }
    let count = roi
        .iter()
        .try_fold(1usize, |a, &b| a.checked_mul(b))
        .ok_or("ROI overflow")?;
    if count > MAX_ROI || config.max_selected_voxels == 0 || config.max_selected_voxels > count {
        return Err("ROI or selected-voxel limit".into());
    }
    let origin = volume.voxel_position(config.roi_min)?;
    let geom = GridGeometry::new(roi, origin, volume.voxel_axes_m())?;
    let mut cropped = Zeroizing::new(Vec::with_capacity(count));
    for z in config.roi_min[2]..=config.roi_max[2] {
        for y in config.roi_min[1]..=config.roi_max[1] {
            let start = config.roi_min[0] + dims[0] * (y + dims[1] * z);
            cropped.extend_from_slice(&volume.voxels()[start..start + roi[0]]);
        }
    }
    let seed = std::array::from_fn(|i| config.seed[i] - config.roi_min[i]);
    let grid = ScalarGrid::new(geom, &cropped)?;
    let mask = SeededThreshold.segment(
        grid,
        &ThresholdOptions {
            lower: config.threshold_low,
            upper: config.threshold_high,
            seeds: vec![seed],
            connectivity: Connectivity::Faces6,
            max_selected_voxels: config.max_selected_voxels,
        },
    )?;
    for z in 0..roi[2] {
        for y in 0..roi[1] {
            for x in 0..roi[0] {
                if (x == 0
                    || y == 0
                    || z == 0
                    || x + 1 == roi[0]
                    || y + 1 == roi[1]
                    || z + 1 == roi[2])
                    && mask.values()[x + roi[0] * (y + roi[1] * z)] != 0
                {
                    return Err("selected component touches ROI boundary; enlarge the ROI or revise the segmentation".into());
                }
            }
        }
    }
    let surface = MarchingTetrahedra.extract(
        mask.grid(),
        IsoOptions {
            limits: ExtractionLimits {
                cells: 2_100_000,
                vertices: 500_000,
                triangles: 1_000_000,
            },
            ..IsoOptions::default()
        },
    )?;
    let vtp = Zeroizing::new(
        BufferVisualizationExporter
            .export(
                surface.mesh(),
                &VertexFields::default(),
                ExportOptions {
                    format: ExportFormat::Vtp,
                    compression: Compression::None,
                    maximum_bytes: 64 * 1024 * 1024,
                },
            )?
            .bytes,
    );
    let nrrd = Zeroizing::new(mask_nrrd(&geom, mask.values())?);
    let seed_world = volume.voxel_position(config.seed)?;
    let mut report = json!({"schema":"heart-seeded-segmentation-result-v1","scope":"seeded intensity component and isosurface; research only, not anatomical or clinical validation","input":{"kind":if demo {"synthetic demo"} else {"caller-selected DICOM series"},"file_count":instances.len(),"content_set_sha256":source_hash,"content_set_convention":"sha256(domain + little-endian u64 count + lexicographically sorted per-file SHA256 bytes)","dimensions":dims,"coordinate_frame":"DICOM BIPED LPS; metres","origin_m":[volume.origin_m().x,volume.origin_m().y,volume.origin_m().z],"axes_m":volume.voxel_axes_m().map(|v|[v.x,v.y,v.z])},"config_sha256":sha(&raw),"roi_min":config.roi_min,"roi_max_inclusive":config.roi_max,"seed":config.seed,"seed_lps_m":[seed_world.x,seed_world.y,seed_world.z],"threshold_range":[config.threshold_low,config.threshold_high],"connectivity":"6-connected","selected_voxels":mask.selected_voxels(),"touches_roi_boundary":false,"surface":{"vertices":surface.mesh().vertices().len(),"triangles":surface.mesh().triangles().len(),"closed":surface.is_closed(),"units":"metres","file":"surface.vtp","sha256":sha(&vtp)},"mask":{"file":"mask.nrrd","sha256":sha(&nrrd),"values":"0 background; 1 selected","origin_lps_m":[origin.x,origin.y,origin.z],"dimensions":roi}});
    report["input"]["max_slice_origin_fit_error_m"] = json!(volume.max_slice_origin_fit_error_m());
    let output = Path::new(opts["--output"]);
    create_private_dir(output)?;
    write_new(&output.join("config.json"), &raw)?;
    write_new(&output.join("mask.nrrd"), &nrrd)?;
    write_new(&output.join("surface.vtp"), &vtp)?;
    write_new(
        &output.join("segmentation.json"),
        &serde_json::to_vec_pretty(&report)?,
    )?;
    eprintln!(
        "Saved {}. Outputs contain image-derived data; research use only.",
        output.display()
    );
    Ok(())
}
