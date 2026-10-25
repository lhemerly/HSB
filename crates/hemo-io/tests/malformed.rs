//! Deterministic parser robustness checks, using small explicit resource limits.
//! These are regression/property smoke tests, not a substitute for long fuzzing.
use hemo_geom::{Point3, TriangleMesh};
use hemo_io::{export::*, *};

fn options() -> ParseOptions {
    ParseOptions {
        units: GeometryUnits::Metres,
        limits: Limits {
            input_bytes: 32_000,
            decoded_bytes: 32_000,
            vertices: 1000,
            triangles: 1000,
            voxels: 1000,
            waveform_samples: 1000,
        },
    }
}
fn fixtures() -> Vec<(MeshFormat, Vec<u8>)> {
    let mesh = TriangleMesh::new(
        vec![
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        vec![[0, 1, 2]],
    )
    .unwrap();
    let mut cases: Vec<_> = [
        (ExportFormat::Gltf, MeshFormat::Gltf),
        (ExportFormat::Glb, MeshFormat::Glb),
        (ExportFormat::Vtp, MeshFormat::Vtp),
    ]
    .into_iter()
    .map(|(format, input)| {
        let data = BufferVisualizationExporter
            .export(
                &mesh,
                &VertexFields::default(),
                ExportOptions {
                    format,
                    compression: Compression::None,
                    maximum_bytes: 32_000,
                },
            )
            .unwrap();
        (input, data.bytes)
    })
    .collect();
    cases.push((MeshFormat::Stl,b"solid\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid\n".to_vec()));
    cases.push((MeshFormat::Ply,b"ply\nformat ascii 1.0\nelement vertex 3\nproperty float x\nproperty float y\nproperty float z\nelement face 1\nproperty list uchar uint vertex_indices\nend_header\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n".to_vec()));
    cases
}

#[test]
fn all_formats_handle_truncation_and_byte_mutations_without_panics() {
    let mut random = 0x4b1d_289e_715c_u64;
    for (format, bytes) in fixtures() {
        for end in 0..bytes.len() {
            let outcome = std::panic::catch_unwind(|| {
                BufferMeshParser.parse(format, &bytes[..end], options())
            });
            assert!(outcome.is_ok(), "truncation panic in {format:?} at {end}");
        }
        for _ in 0..300 {
            let mut mutated = bytes.clone();
            for _ in 0..4 {
                random ^= random << 13;
                random ^= random >> 7;
                random ^= random << 17;
                let index = (random as usize) % mutated.len();
                mutated[index] = (random >> 32) as u8;
            }
            let outcome =
                std::panic::catch_unwind(|| BufferMeshParser.parse(format, &mutated, options()));
            assert!(outcome.is_ok(), "mutation panic in {format:?}");
            if let Ok(mesh) = outcome.unwrap() {
                assert!(mesh.vertices().len() <= 1000);
                assert!(mesh.triangles().len() <= 1000);
                assert!(mesh.surface_area_m2().is_finite());
            }
        }
    }
}

#[test]
fn gltf_integer_overflows_and_unbounded_accessor_counts_are_errors() {
    let (_, json) = fixtures()
        .into_iter()
        .find(|(format, _)| *format == MeshFormat::Gltf)
        .unwrap();
    let original: serde_json::Value = serde_json::from_slice(&json).unwrap();
    for (field, value) in [
        ("count", usize::MAX),
        ("byteOffset", usize::MAX - 3),
        ("bufferView", usize::MAX),
    ] {
        let mut document = original.clone();
        document["accessors"][0][field] = serde_json::json!(value);
        let data = serde_json::to_vec(&document).unwrap();
        let result =
            std::panic::catch_unwind(|| BufferMeshParser.parse(MeshFormat::Gltf, &data, options()));
        assert!(result.is_ok());
        assert!(result.unwrap().is_err());
    }
}
