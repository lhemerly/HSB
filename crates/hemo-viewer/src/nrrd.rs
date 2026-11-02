//! Export a DICOM volume to attached raw NRRD without discarding geometry.
use hemo_io::dicom::VoxelVolume;
use std::io::{self, Write};

/// Values are modality-rescaled float32; coordinates are patient LPS in mm.
/// The output contains image-derived data and must be kept private.
pub fn write_nrrd(volume: &VoxelVolume, output: &mut impl Write) -> io::Result<()> {
    if !volume.biped_patient_coordinates() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "NRRD LPS export requires BIPED patient coordinates",
        ));
    }
    let d = volume.dimensions();
    let axes = volume.voxel_axes_m();
    let origin = volume.origin_m();
    let mm = |v: f64| v * 1000.0;
    if origin.iter().any(|v| !mm(*v).is_finite())
        || axes
            .iter()
            .flat_map(|v| v.iter())
            .any(|v| !mm(*v).is_finite())
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "nonfinite NRRD geometry",
        ));
    }
    let vector = |v: [f64; 3]| format!("({:.17e},{:.17e},{:.17e})", mm(v[0]), mm(v[1]), mm(v[2]));
    let directions = axes.map(|v| vector([v.x, v.y, v.z]));
    let origin = vector([origin.x, origin.y, origin.z]);
    writeln!(output, "NRRD0005")?;
    if let Some(error) = volume.max_slice_origin_fit_error_m() {
        writeln!(
            output,
            "# Maximum source slice-origin affine fit residual in mm: {:.17e}",
            mm(error)
        )?;
    }
    write!(
        output,
        "type: float\ndimension: 3\nspace: left-posterior-superior\nsizes: {} {} {}\nspace directions: {} {} {}\nkinds: domain domain domain\nspace units: \"mm\" \"mm\" \"mm\"\nendian: little\nencoding: raw\nspace origin: {}\n\n",
        d[0], d[1], d[2], directions[0], directions[1], directions[2], origin
    )?;
    let mut chunk = [0u8; 16 * 1024];
    for voxels in volume.voxels().chunks(chunk.len() / 4) {
        for (slot, value) in chunk.chunks_exact_mut(4).zip(voxels) {
            slot.copy_from_slice(&value.to_le_bytes());
        }
        output.write_all(&chunk[..voxels.len() * 4])?;
    }
    Ok(())
}

pub fn mask_nrrd(
    geometry: &hemo_geom::segmentation::GridGeometry,
    values: &[u8],
) -> io::Result<Vec<u8>> {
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
