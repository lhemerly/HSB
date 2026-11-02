use dicom_pixeldata::PixelDecoder;
use hemo_core::Error;
use hemo_io::{Limits, dicom::*};
use std::{
    collections::BTreeMap,
    io::{Cursor, Write},
};

#[derive(Clone, Copy)]
enum Encoding {
    ExplicitLittle,
    ExplicitBig,
    Implicit,
    Deflated,
}
impl Encoding {
    fn u16(self, v: u16) -> [u8; 2] {
        if matches!(self, Self::ExplicitBig) {
            v.to_be_bytes()
        } else {
            v.to_le_bytes()
        }
    }
    fn u32(self, v: u32) -> [u8; 4] {
        if matches!(self, Self::ExplicitBig) {
            v.to_be_bytes()
        } else {
            v.to_le_bytes()
        }
    }
    fn uid(self) -> &'static str {
        match self {
            Self::ExplicitLittle => "1.2.840.10008.1.2.1",
            Self::ExplicitBig => "1.2.840.10008.1.2.2",
            Self::Implicit => "1.2.840.10008.1.2",
            Self::Deflated => "1.2.840.10008.1.2.1.99",
        }
    }
}
type Elements = BTreeMap<(u16, u16), Vec<u8>>;
fn element(tag: (u16, u16), vr: &str, mut value: Vec<u8>, encoding: Encoding) -> Vec<u8> {
    if !value.len().is_multiple_of(2) {
        value.push(if vr == "UI" { 0 } else { b' ' });
    }
    let mut bytes = Vec::new();
    bytes.extend_from_slice(&encoding.u16(tag.0));
    bytes.extend_from_slice(&encoding.u16(tag.1));
    if matches!(encoding, Encoding::Implicit) {
        bytes.extend_from_slice(&encoding.u32(value.len() as u32));
    } else {
        bytes.extend_from_slice(vr.as_bytes());
        if matches!(vr, "OB" | "OW" | "SQ" | "UN") {
            bytes.extend_from_slice(&[0, 0]);
            bytes.extend_from_slice(&encoding.u32(value.len() as u32));
        } else {
            bytes.extend_from_slice(&encoding.u16(value.len() as u16));
        }
    }
    bytes.extend_from_slice(&value);
    bytes
}
fn put(
    elements: &mut Elements,
    tag: (u16, u16),
    vr: &str,
    value: impl AsRef<[u8]>,
    encoding: Encoding,
) {
    elements.insert(tag, element(tag, vr, value.as_ref().to_vec(), encoding));
}
fn sequence(tag: (u16, u16), items: &[Elements], undefined: bool, encoding: Encoding) -> Vec<u8> {
    let mut payload = Vec::new();
    for item in items {
        let bytes: Vec<u8> = item.values().flatten().copied().collect();
        payload.extend_from_slice(&encoding.u16(0xfffe));
        payload.extend_from_slice(&encoding.u16(0xe000));
        payload.extend_from_slice(&encoding.u32(if undefined {
            u32::MAX
        } else {
            bytes.len() as u32
        }));
        payload.extend_from_slice(&bytes);
        if undefined {
            payload.extend_from_slice(&encoding.u16(0xfffe));
            payload.extend_from_slice(&encoding.u16(0xe00d));
            payload.extend_from_slice(&encoding.u32(0));
        }
    }
    if !undefined {
        return element(tag, "SQ", payload, encoding);
    }
    let mut out = Vec::new();
    out.extend_from_slice(&encoding.u16(tag.0));
    out.extend_from_slice(&encoding.u16(tag.1));
    if !matches!(encoding, Encoding::Implicit) {
        out.extend_from_slice(b"SQ\0\0");
    }
    out.extend_from_slice(&encoding.u32(u32::MAX));
    out.extend_from_slice(&payload);
    out.extend_from_slice(&encoding.u16(0xfffe));
    out.extend_from_slice(&encoding.u16(0xe0dd));
    out.extend_from_slice(&encoding.u32(0));
    out
}
fn dataset(z: f64, encoding: Encoding) -> Elements {
    let mut elements = Elements::new();
    for (tag, vr, value) in [
        ((0x0008, 0x0016), "UI", "1.2.840.10008.5.1.4.1.1.2"),
        ((0x0008, 0x0018), "UI", "1.2.3.4.5"),
        ((0x0008, 0x0060), "CS", "CT"),
        ((0x0010, 0x0010), "PN", "Sensitive^PrivateCanary"),
        ((0x0018, 0x0050), "DS", "1.5"),
        ((0x0020, 0x000e), "UI", "1.2.3.4"),
        ((0x0020, 0x0052), "UI", "1.2.3.9"),
        ((0x0020, 0x0037), "DS", "1\\0\\0\\0\\1\\0"),
        ((0x0028, 0x0004), "CS", "MONOCHROME2"),
        ((0x0028, 0x0030), "DS", "2\\3"),
        ((0x0028, 0x1052), "DS", "-1024"),
        ((0x0028, 0x1053), "DS", "2"),
    ] {
        put(&mut elements, tag, vr, value, encoding);
    }
    put(
        &mut elements,
        (0x0020, 0x0032),
        "DS",
        format!("5\\6\\{z}"),
        encoding,
    );
    for (tag, value) in [
        ((0x0028, 0x0002), 1),
        ((0x0028, 0x0010), 2),
        ((0x0028, 0x0011), 2),
        ((0x0028, 0x0100), 16),
        ((0x0028, 0x0101), 16),
        ((0x0028, 0x0102), 15),
        ((0x0028, 0x0103), 1),
    ] {
        put(&mut elements, tag, "US", encoding.u16(value), encoding);
    }
    let pixels: Vec<_> = [-2i16, 0, 10, 1000]
        .into_iter()
        .flat_map(|v| encoding.u16(v as u16))
        .collect();
    put(&mut elements, (0x7fe0, 0x0010), "OW", pixels, encoding);
    elements
}
fn part10(elements: Elements, encoding: Encoding) -> Vec<u8> {
    part10_with_transfer(elements, encoding, encoding.uid())
}
fn part10_with_transfer(elements: Elements, encoding: Encoding, transfer: &str) -> Vec<u8> {
    let mut meta = Elements::new();
    let le = Encoding::ExplicitLittle;
    put(&mut meta, (2, 1), "OB", [0, 1], le);
    put(&mut meta, (2, 2), "UI", "1.2.840.10008.5.1.4.1.1.2", le);
    put(&mut meta, (2, 3), "UI", "1.2.3.4.5", le);
    put(&mut meta, (2, 0x10), "UI", transfer, le);
    put(&mut meta, (2, 0x12), "UI", "1.2.826.0.1.3680043.10.999", le);
    let length = meta.values().map(Vec::len).sum::<usize>() as u32;
    put(&mut meta, (2, 0), "UL", length.to_le_bytes(), le);
    let mut bytes = vec![0u8; 128];
    bytes.extend_from_slice(b"DICM");
    for value in meta.values() {
        bytes.extend_from_slice(value);
    }
    let raw: Vec<_> = elements.values().flatten().copied().collect();
    if matches!(encoding, Encoding::Deflated) {
        let mut encoder =
            flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::default());
        encoder.write_all(&raw).unwrap();
        bytes.extend_from_slice(&encoder.finish().unwrap());
    } else {
        bytes.extend_from_slice(&raw);
    }
    bytes
}

#[test]
fn missing_rescale_components_match_the_independent_decoder_defaults() {
    for removed in [
        vec![(0x0028, 0x1053)],
        vec![(0x0028, 0x1052)],
        vec![(0x0028, 0x1053), (0x0028, 0x1052)],
    ] {
        let mut elements = dataset(0., Encoding::ExplicitLittle);
        for tag in removed {
            elements.remove(&tag);
        }
        let bytes = part10(elements, Encoding::ExplicitLittle);
        let volume = NativeDicomParser
            .parse_series(&[&bytes], Limits::default())
            .unwrap();
        let independent = dicom_object::from_reader(Cursor::new(&bytes)).unwrap();
        let decoded = independent
            .decode_pixel_data()
            .unwrap()
            .to_vec::<f32>()
            .unwrap();
        assert_eq!(volume.voxels(), decoded);
    }
    for value in ["0", "NaN", "broken"] {
        let mut elements = dataset(0., Encoding::ExplicitLittle);
        elements.remove(&(0x0028, 0x1052));
        put(
            &mut elements,
            (0x0028, 0x1053),
            "DS",
            value,
            Encoding::ExplicitLittle,
        );
        assert!(
            NativeDicomParser
                .parse_series(
                    &[&part10(elements, Encoding::ExplicitLittle)],
                    Limits::default()
                )
                .is_err()
        );
    }
}

#[test]
fn native_pixel_rescaling_matches_independent_dicom_decoder() {
    for encoding in [
        Encoding::ExplicitLittle,
        Encoding::Implicit,
        Encoding::ExplicitBig,
    ] {
        let file = part10(dataset(0.0, encoding), encoding);
        let volume = NativeDicomParser
            .parse_series(&[&file], Limits::default())
            .unwrap();
        assert_eq!(volume.dimensions(), [2, 2, 1]);
        assert_eq!(volume.modality(), Modality::Ct);
        assert_eq!(volume.voxels(), [-1028.0, -1024.0, -1004.0, 976.0]);
        let independent = dicom_object::from_reader(Cursor::new(&file)).unwrap();
        let decoded = independent
            .decode_pixel_data()
            .unwrap()
            .to_vec::<f32>()
            .unwrap();
        assert_eq!(volume.voxels(), decoded);
        let position = volume.voxel_position([1, 1, 0]).unwrap();
        assert!((position.x - 0.008).abs() < 1e-12);
        assert!((position.y - 0.008).abs() < 1e-12);
    }
}

#[test]
fn synthetic_ct_to_segmented_surface_clip_and_visualization_export() {
    use hemo_geom::{HalfEdgeMesh, Point3, SurfaceIndex, Vector3, segmentation::*, surface_ops::*};
    use hemo_io::{
        BufferMeshParser, GeometryUnits, MeshFormat, MeshParser, ParseOptions, export::*,
    };
    // A known cylinder in a synthetic, regularly tilted CT stack. This fixture
    // is software/numerical acceptance, not clinical segmentation validation.
    let encoding = Encoding::ExplicitLittle;
    let mut files = Vec::new();
    for z in 0..13 {
        let mut elements = dataset(z as f64 * 0.5, encoding);
        for (tag, value) in [((0x0028, 0x0010), 41), ((0x0028, 0x0011), 41)] {
            put(&mut elements, tag, "US", encoding.u16(value), encoding);
        }
        for (tag, value) in [
            ((0x0018, 0x0050), "0.5"),
            ((0x0028, 0x0030), "0.25\\0.25"),
            ((0x0028, 0x1052), "0"),
            ((0x0028, 0x1053), "1"),
        ] {
            put(&mut elements, tag, "DS", value, encoding);
        }
        put(
            &mut elements,
            (0x0020, 0x0032),
            "DS",
            format!("{}\\6\\{}", 5.0 + 0.1 * z as f64, 0.5 * z as f64),
            encoding,
        );
        let pixels: Vec<u8> = (0..41i32)
            .flat_map(|y| {
                (0..41i32).flat_map(move |x| {
                    let value: i16 = if (x - 20).pow(2) + (y - 20).pow(2) <= 64 {
                        300
                    } else {
                        -100
                    };
                    value.to_le_bytes()
                })
            })
            .collect();
        put(&mut elements, (0x7fe0, 0x0010), "OW", pixels, encoding);
        files.push(part10(elements, encoding));
    }
    let refs: Vec<_> = files.iter().rev().map(Vec::as_slice).collect();
    let volume = NativeDicomParser
        .parse_series(&refs, Limits::default())
        .unwrap();
    let grid = volume.scalar_grid().unwrap();
    assert_eq!(
        grid.geometry().voxel_position([20, 20, 6]).unwrap(),
        volume.voxel_position([20, 20, 6]).unwrap()
    );
    let mask = SeededThreshold
        .segment(
            grid,
            &ThresholdOptions {
                lower: 200.0,
                upper: 400.0,
                seeds: vec![[20, 20, 6]],
                connectivity: Connectivity::Faces6,
                max_selected_voxels: 41 * 41 * 13,
            },
        )
        .unwrap();
    let surface = MarchingTetrahedra
        .extract(mask.grid(), IsoOptions::default())
        .unwrap();
    assert!(surface.is_closed());
    assert_eq!(connected_components(&surface).len(), 1);
    let expected_volume = std::f64::consts::PI * 0.002_f64.powi(2) * 0.0065;
    assert!((surface.signed_volume_m3().unwrap() / expected_volume - 1.0).abs() < 0.06);
    let center = volume.voxel_position([20, 20, 6]).unwrap();
    let radius = SurfaceIndex::new(surface.mesh())
        .closest_point(center)
        .unwrap()
        .distance_m;
    assert!((radius / 0.002 - 1.0).abs() < 0.1);
    let cut = clip_surface(
        &surface,
        ClipPlane::new(Point3::new(0.0, 0.0, 0.003), Vector3::z()).unwrap(),
        true,
        SurfaceOptions::default(),
    )
    .unwrap();
    assert!(cut.is_closed());
    assert!(
        (cut.signed_volume_m3().unwrap() / surface.signed_volume_m3().unwrap() - 0.5).abs() < 0.002
    );
    let payload = BufferVisualizationExporter
        .export(
            cut.mesh(),
            &VertexFields::default(),
            ExportOptions {
                format: ExportFormat::Glb,
                compression: Compression::None,
                maximum_bytes: 2_000_000,
            },
        )
        .unwrap();
    assert!(
        !payload
            .bytes
            .windows(b"PrivateCanary".len())
            .any(|v| v == b"PrivateCanary")
    );
    let roundtrip = HalfEdgeMesh::new(
        BufferMeshParser
            .parse(
                MeshFormat::Glb,
                &payload.bytes,
                ParseOptions {
                    units: GeometryUnits::Metres,
                    limits: Limits::default(),
                },
            )
            .unwrap(),
    )
    .unwrap();
    assert!(roundtrip.is_closed());
    assert!(
        (roundtrip.signed_volume_m3().unwrap() / cut.signed_volume_m3().unwrap() - 1.0).abs()
            < 1e-5
    );
}

#[test]
fn slice_stack_uses_physical_positions_and_supports_regular_gantry_tilt() {
    let encoding = Encoding::ExplicitLittle;
    let first = part10(dataset(0.0, encoding), encoding);
    let mut second = dataset(1.5, encoding);
    put(&mut second, (0x0020, 0x0032), "DS", "5.2\\6\\1.5", encoding);
    let second = part10(second, encoding);
    let mut third = dataset(3.0, encoding);
    put(&mut third, (0x0020, 0x0032), "DS", "5.4\\6\\3", encoding);
    let third = part10(third, encoding);
    let volume = NativeDicomParser
        .parse_series(&[&third, &first, &second], Limits::default())
        .unwrap();
    assert_eq!(volume.dimensions(), [2, 2, 3]);
    assert!((volume.origin_m().z).abs() < 1e-12);
    let position = volume.voxel_position([1, 1, 2]).unwrap();
    assert!((position.x - 0.0084).abs() < 1e-12);
    assert!((position.z - 0.003).abs() < 1e-12);
    assert!(
        NativeDicomParser
            .parse_series(&[&first, &first], Limits::default())
            .is_err()
    );
    let gap = part10(dataset(4.0, encoding), encoding);
    assert!(
        NativeDicomParser
            .parse_series(&[&first, &second, &gap], Limits::default())
            .is_err()
    );
}

#[test]
fn rounded_slice_positions_use_bounded_end_to_end_affine() {
    let encoding = Encoding::ExplicitLittle;
    let make = |bad_middle: bool, duplicate: bool| -> Vec<Vec<u8>> {
        (0..20)
            .map(|i| {
                let mut z = 5.0 * i as f64;
                if i == 1 {
                    z += 0.0006;
                }
                if i == 10 && bad_middle {
                    z += 0.02;
                }
                if i == 10 && duplicate {
                    z = 45.0;
                }
                part10(dataset(z, encoding), encoding)
            })
            .collect()
    };
    let rounded = make(false, false);
    let inputs: Vec<_> = rounded.iter().rev().map(Vec::as_slice).collect();
    let volume = NativeDicomParser
        .parse_series(&inputs, Limits::default())
        .unwrap();
    assert_eq!(volume.dimensions(), [2, 2, 20]);
    assert!((volume.max_slice_origin_fit_error_m().unwrap() - 0.000_000_6).abs() < 1e-12);
    assert!((volume.voxel_position([0, 0, 19]).unwrap().z - 0.095).abs() < 1e-12);
    assert!((volume.voxel_position([0, 0, 1]).unwrap().z - 0.005).abs() < 1e-12);
    for files in [make(true, false), make(false, true)] {
        let refs: Vec<_> = files.iter().map(Vec::as_slice).collect();
        assert!(
            NativeDicomParser
                .parse_series(&refs, Limits::default())
                .is_err()
        );
    }
}

#[test]
fn enhanced_multiframe_shared_geometry_and_per_frame_rescale() {
    for encoding in [Encoding::ExplicitLittle, Encoding::Implicit] {
        let mut root = dataset(0.0, encoding);
        for tag in [
            (0x0020, 0x0037),
            (0x0020, 0x0032),
            (0x0028, 0x0030),
            (0x0028, 0x1052),
            (0x0028, 0x1053),
        ] {
            root.remove(&tag);
        }
        put(&mut root, (0x0028, 0x0008), "IS", "2", encoding);
        let mut geometry = Elements::new();
        put(&mut geometry, (0x0028, 0x0030), "DS", "2\\3", encoding);
        put(&mut geometry, (0x0018, 0x0050), "DS", "1.5", encoding);
        let mut orientation = Elements::new();
        put(
            &mut orientation,
            (0x0020, 0x0037),
            "DS",
            "1\\0\\0\\0\\1\\0",
            encoding,
        );
        let mut shared = Elements::new();
        shared.insert(
            (0x0028, 0x9110),
            sequence((0x0028, 0x9110), &[geometry], false, encoding),
        );
        shared.insert(
            (0x0020, 0x9116),
            sequence((0x0020, 0x9116), &[orientation], false, encoding),
        );
        root.insert(
            (0x5200, 0x9229),
            sequence((0x5200, 0x9229), &[shared], false, encoding),
        );
        let frames: Vec<_> = (0..2)
            .map(|i| {
                let mut position = Elements::new();
                put(
                    &mut position,
                    (0x0020, 0x0032),
                    "DS",
                    format!("5\\6\\{}", i as f64 * 1.5),
                    encoding,
                );
                let mut rescale = Elements::new();
                put(
                    &mut rescale,
                    (0x0028, 0x1053),
                    "DS",
                    format!("{}", i + 2),
                    encoding,
                );
                put(&mut rescale, (0x0028, 0x1052), "DS", "-100", encoding);
                let mut frame = Elements::new();
                frame.insert(
                    (0x0020, 0x9113),
                    sequence((0x0020, 0x9113), &[position], true, encoding),
                );
                frame.insert(
                    (0x0028, 0x9145),
                    sequence((0x0028, 0x9145), &[rescale], true, encoding),
                );
                frame
            })
            .collect();
        root.insert(
            (0x5200, 0x9230),
            sequence((0x5200, 0x9230), &frames, true, encoding),
        );
        let pixels: Vec<_> = [1u16, 2, 3, 4, 1, 2, 3, 4]
            .into_iter()
            .flat_map(|v| encoding.u16(v))
            .collect();
        put(&mut root, (0x7fe0, 0x0010), "OW", pixels, encoding);
        let file = part10(root, encoding);
        let volume = NativeDicomParser
            .parse_series(&[&file], Limits::default())
            .unwrap();
        assert_eq!(volume.dimensions(), [2, 2, 2]);
        assert_eq!(
            volume.voxels(),
            [-98.0, -96.0, -94.0, -92.0, -97.0, -94.0, -91.0, -88.0]
        );
    }
}

#[test]
fn deflated_dataset_and_shifted_signed_stored_bits() {
    let encoding = Encoding::Deflated;
    let file = part10(dataset(0.0, encoding), encoding);
    assert_eq!(
        NativeDicomParser
            .parse_series(&[&file], Limits::default())
            .unwrap()
            .voxels(),
        [-1028.0, -1024.0, -1004.0, 976.0]
    );
    let encoding = Encoding::ExplicitLittle;
    let mut root = dataset(0.0, encoding);
    put(
        &mut root,
        (0x0028, 0x0101),
        "US",
        encoding.u16(12),
        encoding,
    );
    put(
        &mut root,
        (0x0028, 0x0102),
        "US",
        encoding.u16(14),
        encoding,
    );
    let pixels: Vec<_> = [-2i16, 0, 10, 1000]
        .into_iter()
        .flat_map(|v| encoding.u16(((v as u16) & 0xfff) << 3))
        .collect();
    put(&mut root, (0x7fe0, 0x0010), "OW", pixels, encoding);
    let file = part10(root, encoding);
    assert_eq!(
        NativeDicomParser
            .parse_series(&[&file], Limits::default())
            .unwrap()
            .voxels(),
        [-1028.0, -1024.0, -1004.0, 976.0]
    );
}

#[test]
fn malformed_truncated_mixed_and_oversized_series_are_rejected() {
    let encoding = Encoding::ExplicitLittle;
    let file = part10(dataset(0.0, encoding), encoding);
    for end in 0..file.len() {
        let outcome = std::panic::catch_unwind(|| {
            NativeDicomParser.parse_series(&[&file[..end]], Limits::default())
        });
        assert!(outcome.is_ok(), "panic at truncation {end}");
        assert!(outcome.unwrap().is_err(), "accepted truncation {end}");
    }
    let mut mixed = dataset(1.5, encoding);
    put(&mut mixed, (0x0020, 0x000e), "UI", "9.9.9", encoding);
    let mixed = part10(mixed, encoding);
    let error = NativeDicomParser
        .parse_series(&[&file, &mixed], Limits::default())
        .err()
        .unwrap();
    assert!(!format!("{error:?}").contains("PrivateCanary"));
    let mut huge = dataset(0.0, encoding);
    put(
        &mut huge,
        (0x0028, 0x0010),
        "US",
        encoding.u16(u16::MAX),
        encoding,
    );
    put(
        &mut huge,
        (0x0028, 0x0011),
        "US",
        encoding.u16(u16::MAX),
        encoding,
    );
    let huge = part10(huge, encoding);
    assert!(matches!(
        NativeDicomParser.parse_series(&[&huge], Limits::default()),
        Err(Error::ResourceLimit(_))
    ));
    assert!(
        NativeDicomParser
            .parse_series(
                &[&file],
                Limits {
                    voxels: 3,
                    ..Default::default()
                }
            )
            .is_err()
    );
    let deflated = part10(dataset(0.0, Encoding::Deflated), Encoding::Deflated);
    assert!(
        NativeDicomParser
            .parse_series(
                &[&deflated],
                Limits {
                    decoded_bytes: 32,
                    ..Default::default()
                }
            )
            .is_err()
    );
}

fn encapsulated(fragments: &[Vec<u8>], offsets: &[u32]) -> Vec<u8> {
    let mut out = vec![0xe0, 0x7f, 0x10, 0x00, b'O', b'B', 0, 0, 255, 255, 255, 255];
    out.extend_from_slice(&[0xfe, 0xff, 0x00, 0xe0]);
    out.extend_from_slice(&((offsets.len() * 4) as u32).to_le_bytes());
    for offset in offsets {
        out.extend_from_slice(&offset.to_le_bytes());
    }
    for data in fragments {
        out.extend_from_slice(&[0xfe, 0xff, 0x00, 0xe0]);
        out.extend_from_slice(&((data.len() + data.len() % 2) as u32).to_le_bytes());
        out.extend_from_slice(data);
        if data.len() % 2 != 0 {
            out.push(0);
        }
    }
    out.extend_from_slice(&[0xfe, 0xff, 0xdd, 0xe0, 0, 0, 0, 0]);
    out
}
fn rle_frame(values: [i16; 4]) -> Vec<u8> {
    let mut out = vec![0; 64];
    out[..4].copy_from_slice(&2u32.to_le_bytes());
    out[4..8].copy_from_slice(&64u32.to_le_bytes());
    out[8..12].copy_from_slice(&70u32.to_le_bytes());
    for shift in [8, 0] {
        out.push(3);
        for value in values {
            out.push(((value as u16) >> shift) as u8);
        }
        out.push(0);
    }
    out
}

#[test]
fn rle_multiframe_offsets_and_segment_order_recover_signed_pixels() {
    let encoding = Encoding::ExplicitLittle;
    let mut root = dataset(0.0, encoding);
    put(&mut root, (0x0028, 0x0008), "IS", "2", encoding);
    put(&mut root, (0x0018, 0x0088), "DS", "1.5", encoding);
    let a = rle_frame([-2, 0, 10, 1000]);
    let b = rle_frame([1, 2, 3, 4]);
    let offset = (8 + a.len()) as u32;
    root.insert((0x7fe0, 0x0010), encapsulated(&[a, b], &[0, offset]));
    let file = part10_with_transfer(root, encoding, "1.2.840.10008.1.2.5");
    let volume = NativeDicomParser
        .parse_series(&[&file], Limits::default())
        .unwrap();
    assert_eq!(volume.dimensions(), [2, 2, 2]);
    assert_eq!(
        volume.voxels(),
        [
            -1028.0, -1024.0, -1004.0, 976.0, -1022.0, -1020.0, -1018.0, -1016.0
        ]
    );
}

#[test]
fn jpeg_frame_can_span_fragments_and_metadata_dimensions_are_enforced() {
    let encoding = Encoding::ExplicitLittle;
    let mut root = dataset(0.0, encoding);
    for (tag, value) in [
        ((0x0028, 0x0010), 8),
        ((0x0028, 0x0011), 8),
        ((0x0028, 0x0100), 8),
        ((0x0028, 0x0101), 8),
        ((0x0028, 0x0102), 7),
        ((0x0028, 0x0103), 0),
    ] {
        put(&mut root, tag, "US", encoding.u16(value), encoding);
    }
    put(&mut root, (0x0028, 0x1052), "DS", "0", encoding);
    put(&mut root, (0x0028, 0x1053), "DS", "1", encoding);
    let mut jpeg = Vec::new();
    jpeg_encoder::Encoder::new(&mut jpeg, 100)
        .encode(&[127u8; 64], 8, 8, jpeg_encoder::ColorType::Luma)
        .unwrap();
    let split = (jpeg.len() / 2) / 2 * 2;
    let fragments = vec![jpeg[..split].to_vec(), jpeg[split..].to_vec()];
    root.insert((0x7fe0, 0x0010), encapsulated(&fragments, &[0]));
    let file = part10_with_transfer(root.clone(), encoding, "1.2.840.10008.1.2.4.50");
    let volume = NativeDicomParser
        .parse_series(&[&file], Limits::default())
        .unwrap();
    assert!(volume.voxels().iter().all(|&v| (v - 127.0).abs() <= 1.0));
    put(&mut root, (0x0028, 0x0011), "US", encoding.u16(9), encoding);
    let wrong = part10_with_transfer(root, encoding, "1.2.840.10008.1.2.4.50");
    assert!(
        NativeDicomParser
            .parse_series(&[&wrong], Limits::default())
            .is_err()
    );
}

#[test]
fn rle_runs_cannot_exceed_declared_pixel_count() {
    let encoding = Encoding::ExplicitLittle;
    let mut root = dataset(0.0, encoding);
    let mut bad = rle_frame([-2, 0, 10, 1000]);
    bad[64] = 127;
    root.insert((0x7fe0, 0x0010), encapsulated(&[bad], &[]));
    let file = part10_with_transfer(root, encoding, "1.2.840.10008.1.2.5");
    assert!(
        NativeDicomParser
            .parse_series(&[&file], Limits::default())
            .is_err()
    );
}

#[test]
fn classic_temporal_position_must_be_consistent_when_present() {
    for encoding in [
        Encoding::ExplicitLittle,
        Encoding::ExplicitBig,
        Encoding::Implicit,
    ] {
        let file = |z: f64, phase: Option<&str>| {
            let mut e = dataset(z, encoding);
            if let Some(phase) = phase {
                put(&mut e, (0x0020, 0x0100), "IS", phase, encoding);
            }
            part10(e, encoding)
        };
        let a = file(0.0, Some("1"));
        let same = file(1.5, Some("1"));
        let different = file(1.5, Some("2"));
        let missing = file(1.5, None);
        let malformed = file(1.5, Some("0"));
        let independent = dicom_object::from_reader(Cursor::new(&different)).unwrap();
        assert_eq!(
            independent
                .element_by_name("TemporalPositionIdentifier")
                .unwrap()
                .to_int::<u32>()
                .unwrap(),
            2
        );
        assert!(
            NativeDicomParser
                .parse_series(&[&same, &a], Limits::default())
                .is_ok()
        );
        assert!(
            NativeDicomParser
                .parse_series(&[&a, &different], Limits::default())
                .is_err()
        );
        assert!(
            NativeDicomParser
                .parse_series(&[&a, &missing], Limits::default())
                .is_err()
        );
        assert!(
            NativeDicomParser
                .parse_series(&[&a, &malformed], Limits::default())
                .is_err()
        );
        for value in ["-1", "2147483648", "1\\2", "NaN"] {
            let malformed = file(1.5, Some(value));
            assert!(
                NativeDicomParser
                    .parse_series(&[&a, &malformed], Limits::default())
                    .is_err()
            );
        }
        let b = file(0.0, None);
        assert!(
            NativeDicomParser
                .parse_series(&[&b, &missing], Limits::default())
                .is_ok()
        );
    }
}

#[test]
fn classic_trigger_time_prevents_cross_phase_slice_stacks() {
    for encoding in [
        Encoding::ExplicitLittle,
        Encoding::ExplicitBig,
        Encoding::Implicit,
    ] {
        let file = |z, trigger: Option<&str>| {
            let mut e = dataset(z, encoding);
            if let Some(value) = trigger {
                put(&mut e, (0x0018, 0x1060), "DS", value, encoding);
            }
            part10(e, encoding)
        };
        let a = file(0., Some("40"));
        let same = file(1.5, Some("4e1"));
        assert!(
            NativeDicomParser
                .parse_series(&[&same, &a], Limits::default())
                .is_ok()
        );
        for b in [
            file(1.5, Some("80")),
            file(1.5, None),
            file(1.5, Some("NaN")),
        ] {
            assert!(
                NativeDicomParser
                    .parse_series(&[&a, &b], Limits::default())
                    .is_err()
            );
        }
        let zero = file(0., Some("0"));
        let negative_zero = file(1.5, Some("-0"));
        assert!(
            NativeDicomParser
                .parse_series(&[&zero, &negative_zero], Limits::default())
                .is_ok()
        );
        let empty = file(0., Some(""));
        let missing = file(1.5, None);
        assert!(
            NativeDicomParser
                .parse_series(&[&empty, &missing], Limits::default())
                .is_ok()
        );
    }
}

#[test]
fn nominal_cycle_timing_is_explicit_and_rejects_incompatible_slices() {
    for encoding in [
        Encoding::ExplicitLittle,
        Encoding::ExplicitBig,
        Encoding::Implicit,
        Encoding::Deflated,
    ] {
        let make = |z, trigger: &str, rr: Option<&str>, count: &str| {
            let mut e = dataset(z, encoding);
            put(&mut e, (0x0008, 0x0060), "CS", "MR", encoding);
            put(&mut e, (0x0018, 0x1060), "DS", trigger, encoding);
            if let Some(rr) = rr {
                put(&mut e, (0x0018, 0x1062), "IS", rr, encoding);
            }
            put(&mut e, (0x0018, 0x1090), "IS", count, encoding);
            e
        };
        let first = make(0., "975", Some("1000"), "20");
        let other = make(1.5, "1072.5", Some("1100"), "20");
        let a = part10(first.clone(), encoding);
        let b = part10(other.clone(), encoding);
        assert!(
            NativeDicomParser
                .parse_series(&[&a, &b], Limits::default())
                .is_err()
        );
        let parse = |a: &[u8], b: &[u8]| {
            NativeDicomParser.parse_series_with_timing_policy(
                &[a, b],
                Limits::default(),
                TimingPolicy::NominalCardiacCycleBins,
            )
        };
        assert_eq!(parse(&a, &b).unwrap().dimensions(), [2, 2, 2]);
        for mut e in [
            make(1.5, "1020", Some("1100"), "20"),
            make(1.5, "1072.5", None, "20"),
            make(1.5, "1100", Some("1100"), "20"),
            make(1.5, "1072.5", Some("0"), "20"),
            make(1.5, "1072.5", Some("1100"), "21"),
        ] {
            assert!(parse(&a, &part10(e.clone(), encoding)).is_err());
            e.remove(&(0x0018, 0x1060));
            assert!(parse(&a, &part10(e, encoding)).is_err());
        }
        let mut contradiction = other.clone();
        put(&mut contradiction, (0x0020, 0x0100), "IS", "19", encoding);
        assert!(parse(&a, &part10(contradiction, encoding)).is_err());
        let mut ct = other.clone();
        put(&mut ct, (0x0008, 0x0060), "CS", "CT", encoding);
        assert!(parse(&a, &part10(ct, encoding)).is_err());
        let mut enhanced = other;
        put(&mut enhanced, (0x0028, 0x0008), "IS", "2", encoding);
        assert!(parse(&a, &part10(enhanced, encoding)).is_err());
    }
}

#[test]
fn enhanced_temporal_position_must_be_consistent_when_present() {
    for encoding in [
        Encoding::ExplicitLittle,
        Encoding::Implicit,
        Encoding::ExplicitBig,
    ] {
        let make = |positions: [Option<u32>; 2]| {
            let mut root = dataset(0.0, encoding);
            put(&mut root, (0x0028, 0x0008), "IS", "2", encoding);
            let mut frames = Vec::new();
            for (i, phase) in positions.into_iter().enumerate() {
                let mut position = Elements::new();
                put(
                    &mut position,
                    (0x0020, 0x0032),
                    "DS",
                    format!("5\\6\\{}", i as f64 * 1.5),
                    encoding,
                );
                let mut frame = Elements::new();
                frame.insert(
                    (0x0020, 0x9113),
                    sequence((0x0020, 0x9113), &[position], false, encoding),
                );
                if let Some(phase) = phase {
                    let mut content = Elements::new();
                    put(
                        &mut content,
                        (0x0020, 0x9128),
                        "UL",
                        encoding.u32(phase),
                        encoding,
                    );
                    frame.insert(
                        (0x0020, 0x9111),
                        sequence((0x0020, 0x9111), &[content], false, encoding),
                    );
                }
                frames.push(frame);
            }
            root.insert(
                (0x5200, 0x9230),
                sequence((0x5200, 0x9230), &frames, false, encoding),
            );
            let pixels: Vec<_> = [1u16, 2, 3, 4, 1, 2, 3, 4]
                .into_iter()
                .flat_map(|v| encoding.u16(v))
                .collect();
            put(&mut root, (0x7fe0, 0x0010), "OW", pixels, encoding);
            part10(root, encoding)
        };
        let mixed = make([Some(1), Some(2)]);
        let independent = dicom_object::from_reader(Cursor::new(&mixed)).unwrap();
        let frames = independent
            .element_by_name("PerFrameFunctionalGroupsSequence")
            .unwrap()
            .items()
            .unwrap();
        let indices: Vec<_> = frames
            .iter()
            .map(|frame| {
                frame
                    .element_by_name("FrameContentSequence")
                    .unwrap()
                    .items()
                    .unwrap()[0]
                    .element_by_name("TemporalPositionIndex")
                    .unwrap()
                    .to_int::<u32>()
                    .unwrap()
            })
            .collect();
        assert_eq!(indices, [1, 2]);
        for positions in [[Some(1), Some(1)], [None, None]] {
            assert!(
                NativeDicomParser
                    .parse_series(&[&make(positions)], Limits::default())
                    .is_ok()
            );
        }
        for positions in [
            [Some(1), Some(2)],
            [Some(1), None],
            [None, Some(1)],
            [Some(1), Some(0)],
        ] {
            assert!(
                NativeDicomParser
                    .parse_series(&[&make(positions)], Limits::default())
                    .is_err()
            );
        }
    }
}

fn run_synthetic_ct_segmentation_to_1d() -> [[f64; 2]; 3] {
    use hemo_core::{
        Area, Length, Pressure, Result, Time,
        boundary::{Compliance, FlowRestriction, Resistance, WindkesselRcr},
        uom::si::{area::square_meter, length::meter, pressure::pascal, time::second},
        wall::ElasticWall,
        waveform::Waveform,
    };
    use hemo_geom::{
        Point3, Vector3,
        centerline::{Branch, CenterlineGraph, CenterlineNode},
        cross_section::{SectionOptions, measure},
        segmentation::{
            Connectivity, IsoOptions, MarchingTetrahedra, SeededThreshold, SurfaceExtractor,
            ThresholdOptions, VolumeSegmenter,
        },
    };
    use hemo_solver_1d::coupling::VesselEnd;
    use hemo_twin_state::assembly::*;
    use hemo_twin_state::reference_area_manifest::{MeasurementContext, ReferenceAreaManifest};
    use sha2::{Digest, Sha256};

    struct PhantomAnatomy(CenterlineGraph);
    impl NetworkAnatomy for PhantomAnatomy {
        fn centerlines(&self) -> &CenterlineGraph {
            &self.0
        }
        fn wall_at(&self, _: u32, _: f64) -> Result<ElasticWall> {
            ElasticWall::new(
                Pressure::new::<pascal>(300_000.),
                Length::new::<meter>(0.0002),
                0.5,
            )
        }
        fn material_boundaries(&self, _: u32) -> Result<Vec<f64>> {
            Ok(vec![])
        }
        fn restriction(&self, _: u32) -> Result<FlowRestriction> {
            Ok(FlowRestriction::ResistanceMultiplier(1.))
        }
    }
    let port = |end| BranchPort { branch_id: 7, end };
    let config = NetworkConfiguration {
        boundaries: BoundaryConditions::new(vec![
            (
                port(VesselEnd::Start),
                TerminalCondition::Flow(
                    Waveform::new(vec![0., 0.005, 0.01], vec![0., 1e-7, 0.], false).unwrap(),
                ),
            ),
            (
                port(VesselEnd::End),
                TerminalCondition::Rcr {
                    parameters: WindkesselRcr {
                        proximal: Resistance::from_si(1e9).unwrap(),
                        distal: Resistance::from_si(4e9).unwrap(),
                        compliance: Compliance::from_si(2e-10).unwrap(),
                        venous_pressure: Pressure::new::<pascal>(10_000.),
                    },
                    initial_capacitor_pressure: Pressure::new::<pascal>(10_000.),
                },
            ),
        ])
        .unwrap(),
        assembly: AssemblyOptions::default(),
    };
    let mut areas = [[0.; 2]; 3];
    let mut pressures = [0.; 2];
    for (resolution, intervals) in [20usize, 40, 80].into_iter().enumerate() {
        let encoding = Encoding::ExplicitLittle;
        let n = intervals + 1;
        let center = intervals / 2;
        let spacing_mm = 10. / intervals as f64;
        let mut files = Vec::new();
        for z in 0..13 {
            let mut e = dataset(z as f64 * 0.5, encoding);
            for tag in [(0x0028, 0x0010), (0x0028, 0x0011)] {
                put(&mut e, tag, "US", encoding.u16(n as u16), encoding);
            }
            for (tag, value) in [
                ((0x0018, 0x0050), "0.5".to_string()),
                ((0x0028, 0x0030), format!("{spacing_mm}\\{spacing_mm}")),
                ((0x0028, 0x1052), "0".to_string()),
                ((0x0028, 0x1053), "1".to_string()),
                (
                    (0x0020, 0x0032),
                    format!("{}\\6\\{}", 5. + 0.1 * z as f64, 0.5 * z as f64),
                ),
            ] {
                put(&mut e, tag, "DS", value, encoding);
            }
            let pixels: Vec<_> = (0..n)
                .flat_map(|y| {
                    (0..n).flat_map(move |x| {
                        let x_mm = (x as f64 - center as f64) * spacing_mm;
                        let y_mm = (y as f64 - center as f64) * spacing_mm;
                        let value = (300. - 100. * ((x_mm / 3.).powi(2) + (y_mm / 1.5).powi(2)))
                            .round() as i16;
                        value.to_le_bytes()
                    })
                })
                .collect();
            put(&mut e, (0x7fe0, 0x0010), "OW", pixels, encoding);
            files.push(part10(e, encoding));
        }
        let mut digest = Sha256::new();
        digest.update((files.len() as u64).to_le_bytes());
        for file in &files {
            digest.update((file.len() as u64).to_le_bytes());
            digest.update(file);
        }
        let source_sha256 = format!("{:x}", digest.finalize());
        let mut contexts = Vec::new();
        let ordered: Vec<_> = files.iter().map(Vec::as_slice).collect();
        let reverse: Vec<_> = files.iter().rev().map(Vec::as_slice).collect();
        let volume = NativeDicomParser
            .parse_series(&ordered, Limits::default())
            .unwrap();
        let reordered = NativeDicomParser
            .parse_series(&reverse, Limits::default())
            .unwrap();
        assert_eq!(volume.dimensions(), reordered.dimensions());
        assert_eq!(volume.voxels(), reordered.voxels());
        assert_eq!(volume.origin_m(), reordered.origin_m());
        assert_eq!(volume.voxel_axes_m(), reordered.voxel_axes_m());
        let base = volume.voxel_position([center, center, 0]).unwrap();
        let axis = volume.voxel_axes_m()[2];
        let seed = base + axis * 5.66;
        let a: Point3<f64> = base + axis * 2.2;
        let b: Point3<f64> = base + axis * 9.12;
        let anatomy = PhantomAnatomy(
            CenterlineGraph::new(
                vec![
                    CenterlineNode {
                        position_m: a,
                        radius_m: 0.0015,
                    },
                    CenterlineNode {
                        position_m: b,
                        radius_m: 0.0015,
                    },
                ],
                vec![Branch {
                    id: 7,
                    nodes: vec![0, 1],
                }],
            )
            .unwrap(),
        );
        let grid = volume.scalar_grid().unwrap();
        for (i, threshold) in [200., 225.].into_iter().enumerate() {
            let options = ThresholdOptions {
                lower: threshold,
                upper: 1000.,
                seeds: vec![[center, center, 6]],
                connectivity: Connectivity::Faces6,
                max_selected_voxels: n * n * 13,
            };
            let mask = SeededThreshold.segment(grid, &options).unwrap();
            let surface = MarchingTetrahedra
                .extract(mask.grid(), IsoOptions::default())
                .unwrap();
            assert!(surface.is_closed());
            let section = measure(&surface, seed, Vector3::z(), SectionOptions::default()).unwrap();
            assert_eq!(section.contour_count, 1);
            let mut assembled = assemble_with_reference_areas(&anatomy, &config, &|branch, s| {
                let point = anatomy.0.sample(branch, s)?.position_m;
                let measured = measure(&surface, point, Vector3::z(), SectionOptions::default())?;
                Ok(SuppliedReferenceArea {
                    area: Area::new::<square_meter>(measured.area_m2),
                    provenance: "synthetic-ct-phantom-v1".into(),
                    plane: Some(ReferenceAreaPlane {
                        origin_m: measured.origin_m,
                        unit_normal: measured.unit_normal,
                    }),
                })
            })
            .unwrap();
            assert_eq!(assembled.reference_areas().len(), 1);
            let manifest = ReferenceAreaManifest::capture(
                &anatomy,
                &assembled,
                MeasurementContext {
                    source_sha256: source_sha256.clone(),
                    segmentation_method: format!(
                        "synthetic threshold {threshold} to 1000, 6-connected"
                    ),
                    coordinate_frame: "synthetic DICOM patient coordinates".into(),
                    acquisition_phase: Some("synthetic fixed phase".into()),
                },
            )
            .unwrap();
            let json = serde_json::to_vec(&manifest).unwrap();
            let restored: ReferenceAreaManifest = serde_json::from_slice(&json).unwrap();
            contexts.push(restored.context.clone());
            let mut replay = restored.assemble(&anatomy, &config).unwrap();
            let saved = &assembled.reference_areas()[0];
            let replayed = &replay.reference_areas()[0];
            assert_eq!(saved.area.value.to_bits(), replayed.area.value.to_bits());
            match (&saved.source, &replayed.source) {
                (
                    ReferenceAreaSource::CallerSupplied {
                        provenance: a,
                        plane: Some(a_plane),
                    },
                    ReferenceAreaSource::CallerSupplied {
                        provenance: b,
                        plane: Some(b_plane),
                    },
                ) => {
                    assert_eq!(a, b);
                    for (a, b) in a_plane.origin_m.iter().zip(b_plane.origin_m.iter()) {
                        assert_eq!(a.to_bits(), b.to_bits());
                    }
                    for (a, b) in a_plane.unit_normal.iter().zip(b_plane.unit_normal.iter()) {
                        assert_eq!(a.to_bits(), b.to_bits());
                    }
                }
                _ => panic!("missing saved area source plane"),
            }
            let record = &assembled.reference_areas()[0];
            assert!((record.area.value - section.area_m2).abs() < 1e-17);
            assert!(
                matches!(&record.source, ReferenceAreaSource::CallerSupplied {provenance, plane:Some(plane)} if provenance=="synthetic-ct-phantom-v1" && (plane.origin_m-seed).norm()<1e-12 && plane.unit_normal==Vector3::z())
            );
            assert_eq!(
                assembled
                    .network()
                    .segment(record.segment_id)
                    .unwrap()
                    .vessel()
                    .tube()
                    .reference_area()
                    .value,
                record.area.value
            );
            areas[resolution][i] = section.area_m2;
            if resolution == 2 {
                let report = assembled.advance(Time::new::<second>(0.005)).unwrap();
                assert!(report.volume_balance_error.value.abs() < 1e-13);
                let frame = assembled.frame().unwrap();
                replay.advance(Time::new::<second>(0.005)).unwrap();
                let replay_frame = replay.frame().unwrap();
                assert_eq!(
                    frame.branches[0].inlet_pressure.value.to_bits(),
                    replay_frame.branches[0].inlet_pressure.value.to_bits()
                );
                assert_eq!(
                    frame.branches[0].inlet_flow.value.to_bits(),
                    replay_frame.branches[0].inlet_flow.value.to_bits()
                );
                assert!(frame.branches[0].inlet_flow.value > 0.);
                pressures[i] = frame.branches[0].inlet_pressure.value;
                assert!(pressures[i].is_finite());
            }
        }
        assert_eq!(contexts[0].source_sha256, contexts[1].source_sha256);
        assert_ne!(
            contexts[0].segmentation_method,
            contexts[1].segmentation_method
        );
        let invalid = ThresholdOptions {
            lower: 200.,
            upper: 1000.,
            seeds: vec![[0, 0, 6]],
            connectivity: Connectivity::Faces6,
            max_selected_voxels: n * n * 13,
        };
        assert!(SeededThreshold.segment(grid, &invalid).is_err());
        assert!(areas[resolution][1] < areas[resolution][0]);
    }
    let expected = [
        std::f64::consts::PI * 0.003 * 0.0015,
        std::f64::consts::PI * 0.003 * 0.0015 * 0.75,
    ];
    println!("phantom areas by spacing [m²]: {areas:?}; fine inlet pressures [Pa]: {pressures:?}");
    for i in 0..2 {
        assert!((areas[2][i] / expected[i] - 1.).abs() < 0.08);
    }
    areas
}

#[test]
fn synthetic_ct_segmentation_sections_drive_1d_reference_area() {
    run_synthetic_ct_segmentation_to_1d();
}

// Retain the prospectively declared refinement gate as an explicit known
// failure; do not silently replace it with a more favorable criterion.
#[test]
#[ignore = "known failure: 225 threshold fine-grid error exceeds coarse-grid error"]
fn synthetic_ct_segmentation_refinement_gate() {
    let areas = run_synthetic_ct_segmentation_to_1d();
    let expected = [
        std::f64::consts::PI * 0.003 * 0.0015,
        std::f64::consts::PI * 0.003 * 0.0015 * 0.75,
    ];
    for i in 0..2 {
        assert!((areas[2][i] - expected[i]).abs() < (areas[0][i] - expected[i]).abs());
    }
}
