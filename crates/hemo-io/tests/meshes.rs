use base64::Engine;
use hemo_core::Error;
use hemo_geom::{HalfEdgeMesh, Point3, TriangleMesh};
use hemo_io::{export::*, *};
use serde_json::{Value, json};
use std::io::Read;

fn options() -> ParseOptions {
    ParseOptions {
        units: GeometryUnits::Metres,
        limits: Limits::default(),
    }
}
fn tetra() -> TriangleMesh {
    TriangleMesh::new(
        vec![
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
        ],
        vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]],
    )
    .unwrap()
}
fn equivalent(a: &TriangleMesh, b: &TriangleMesh) {
    assert_eq!(a.vertices().len(), b.vertices().len());
    assert_eq!(a.triangles().len(), b.triangles().len());
    assert!((a.surface_area_m2() - b.surface_area_m2()).abs() < 1e-6);
    for p in a.vertices() {
        assert!(b.vertices().iter().any(|q| (p - q).norm() < 1e-6));
    }
    assert!(
        (HalfEdgeMesh::new(b.clone())
            .unwrap()
            .signed_volume_m3()
            .unwrap()
            - 1.0 / 6.0)
            .abs()
            < 1e-6
    );
}
fn export(format: ExportFormat) -> ExportPayload {
    BufferVisualizationExporter
        .export(
            &tetra(),
            &VertexFields::default(),
            ExportOptions {
                format,
                compression: Compression::None,
                maximum_bytes: 100_000,
            },
        )
        .unwrap()
}

#[test]
fn stl_ascii_binary_and_solid_binary_header_reconstruct_closed_topology() {
    let mesh = tetra();
    let mut ascii = String::from("solid private source label\n");
    let mut binary = vec![0u8; 80];
    binary[..5].copy_from_slice(b"solid");
    binary.extend_from_slice(&4u32.to_le_bytes());
    for &face in mesh.triangles() {
        ascii.push_str("facet normal 0 0 1\nouter loop\n");
        binary.extend_from_slice(&[0; 12]);
        for i in face {
            let p = mesh.vertices()[i as usize];
            ascii.push_str(&format!("vertex {} {} {}\n", p.x, p.y, p.z));
            for v in [p.x, p.y, p.z] {
                binary.extend_from_slice(&(v as f32).to_le_bytes());
            }
        }
        ascii.push_str("endloop\nendfacet\n");
        binary.extend_from_slice(&0u16.to_le_bytes());
    }
    ascii.push_str("endsolid private source label\n");
    for data in [ascii.as_bytes(), binary.as_slice()] {
        equivalent(
            &mesh,
            &BufferMeshParser
                .parse(MeshFormat::Stl, data, options())
                .unwrap(),
        );
    }
    let scaled = BufferMeshParser
        .parse(
            MeshFormat::Stl,
            &binary,
            ParseOptions {
                units: GeometryUnits::Millimetres,
                ..options()
            },
        )
        .unwrap();
    assert!((scaled.surface_area_m2() / mesh.surface_area_m2() - 1e-6).abs() < 1e-15);
    binary[80..84].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(
        BufferMeshParser
            .parse(MeshFormat::Stl, &binary, options())
            .is_err()
    );
}

#[test]
fn ply_ascii_and_both_binary_orders_ignore_metadata() {
    let mesh = tetra();
    for encoding in ["ascii", "binary_little_endian", "binary_big_endian"] {
        let mut data=format!("ply\nformat {encoding} 1.0\ncomment patient metadata must be discarded\nelement vertex 4\nproperty float x\nproperty float y\nproperty float z\nproperty uchar red\nelement face 4\nproperty list uchar int vertex_indices\nend_header\n").into_bytes();
        for p in mesh.vertices() {
            if encoding == "ascii" {
                data.extend_from_slice(format!("{} {} {} 123\n", p.x, p.y, p.z).as_bytes());
            } else {
                for v in [p.x, p.y, p.z] {
                    data.extend_from_slice(&if encoding == "binary_little_endian" {
                        (v as f32).to_le_bytes()
                    } else {
                        (v as f32).to_be_bytes()
                    });
                }
                data.push(123);
            }
        }
        for face in mesh.triangles() {
            if encoding == "ascii" {
                data.extend_from_slice(
                    format!("3 {} {} {}\n", face[0], face[1], face[2]).as_bytes(),
                );
            } else {
                data.push(3);
                for &i in face {
                    data.extend_from_slice(&if encoding == "binary_little_endian" {
                        (i as i32).to_le_bytes()
                    } else {
                        (i as i32).to_be_bytes()
                    });
                }
            }
        }
        equivalent(
            &mesh,
            &BufferMeshParser
                .parse(MeshFormat::Ply, &data, options())
                .unwrap(),
        );
    }
}

#[test]
fn concave_polygons_triangulate_without_filling_the_notch() {
    let data=b"ply\nformat ascii 1.0\nelement vertex 6\nproperty double x\nproperty double y\nproperty double z\nelement face 1\nproperty list uchar uint vertex_indices\nend_header\n0 0 0\n2 0 0\n2 1 0\n1 1 0\n1 2 0\n0 2 0\n6 0 1 2 3 4 5\n";
    let mesh = BufferMeshParser
        .parse(MeshFormat::Ply, data, options())
        .unwrap();
    assert_eq!(mesh.triangles().len(), 4);
    assert!((mesh.surface_area_m2() - 3.0).abs() < 1e-12);
    let topology = HalfEdgeMesh::new(mesh).unwrap();
    assert_eq!(topology.boundary_loops()[0].len(), 6);
}

#[test]
fn gltf_and_glb_roundtrip_and_independent_gltf_validation() {
    for (format, input) in [
        (ExportFormat::Gltf, MeshFormat::Gltf),
        (ExportFormat::Glb, MeshFormat::Glb),
    ] {
        let data = export(format);
        gltf::Gltf::from_slice(&data.bytes).unwrap();
        equivalent(
            &tetra(),
            &BufferMeshParser
                .parse(input, &data.bytes, options())
                .unwrap(),
        );
    }
}

#[test]
fn gltf_applies_scene_transform_and_negative_determinant_winding() {
    let mut doc: Value = serde_json::from_slice(&export(ExportFormat::Gltf).bytes).unwrap();
    doc["nodes"][0]["translation"] = json!([2.0, 3.0, 4.0]);
    doc["nodes"][0]["scale"] = json!([-1.0, 1.0, 1.0]);
    let mesh = BufferMeshParser
        .parse(
            MeshFormat::Gltf,
            &serde_json::to_vec(&doc).unwrap(),
            options(),
        )
        .unwrap();
    assert!(
        mesh.vertices()
            .iter()
            .any(|p| *p == Point3::new(1.0, 3.0, 4.0))
    );
    assert!(
        (HalfEdgeMesh::new(mesh).unwrap().signed_volume_m3().unwrap() - 1.0 / 6.0).abs() < 1e-12
    );
    doc["nodes"][0]["children"] = json!([0]);
    assert!(
        BufferMeshParser
            .parse(
                MeshFormat::Gltf,
                &serde_json::to_vec(&doc).unwrap(),
                options()
            )
            .is_err()
    );
}

#[test]
fn gltf_sparse_positions_are_materialized_and_external_resources_rejected() {
    let mut data = vec![0u8, 1, 2, 0];
    for v in [0.0f32, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0] {
        data.extend_from_slice(&v.to_le_bytes());
    }
    let mut doc = json!({"asset":{"version":"2.0"},"meshes":[{"primitives":[{"attributes":{"POSITION":0}}]}],
        "buffers":[{"byteLength":data.len(),"uri":format!("data:application/octet-stream;base64,{}",base64::engine::general_purpose::STANDARD.encode(data))}],
        "bufferViews":[{"buffer":0,"byteLength":3},{"buffer":0,"byteOffset":4,"byteLength":36}],
        "accessors":[{"componentType":5126,"count":3,"type":"VEC3","sparse":{"count":3,"indices":{"bufferView":0,"componentType":5121},"values":{"bufferView":1}}}]
    });
    let parsed = BufferMeshParser
        .parse(
            MeshFormat::Gltf,
            &serde_json::to_vec(&doc).unwrap(),
            options(),
        )
        .unwrap();
    assert_eq!(parsed.surface_area_m2(), 0.5);
    for uri in [
        "file:///etc/passwd",
        "../../patient.bin",
        "https://example.com/private.bin",
    ] {
        doc["buffers"][0]["uri"] = json!(uri);
        assert!(matches!(
            BufferMeshParser.parse(
                MeshFormat::Gltf,
                &serde_json::to_vec(&doc).unwrap(),
                options()
            ),
            Err(Error::Unsupported(_))
        ));
    }
}

#[test]
fn glb_vertex_fields_survive_an_independent_accessor_reader_and_gzip() {
    let pressure = [11000.0, 12000.0, 13000.0, 14000.0];
    let velocity = [[1.0, 2.0, 3.0]; 4];
    let wss = [[2.0, 0.0, 0.0]; 4];
    let osi = [0.0, 0.1, 0.2, 0.5];
    let fields = VertexFields {
        pressure_pa: Some(&pressure),
        velocity_m_s: Some(&velocity),
        wss_pa: Some(&wss),
        osi: Some(&osi),
        ..Default::default()
    };
    let result = BufferVisualizationExporter
        .export(
            &tetra(),
            &fields,
            ExportOptions {
                format: ExportFormat::Glb,
                compression: Compression::Gzip,
                maximum_bytes: 100_000,
            },
        )
        .unwrap();
    assert_eq!(result.media_type, "model/gltf-binary");
    assert_eq!(result.content_encoding, Some("gzip"));
    let mut decoded = Vec::new();
    flate2::read::GzDecoder::new(result.bytes.as_slice())
        .read_to_end(&mut decoded)
        .unwrap();
    let file = gltf::Gltf::from_slice(&decoded).unwrap();
    let blob = file.blob.as_ref().unwrap();
    let primitive = file.meshes().next().unwrap().primitives().next().unwrap();
    let attributes: Vec<_> = primitive.attributes().collect();
    for (name, expected) in [
        ("_PRESSURE_PA", pressure.as_slice()),
        ("_OSI", osi.as_slice()),
    ] {
        let accessor=&attributes.iter().find(|(semantic,_)|matches!(semantic,gltf::Semantic::Extras(value) if value==name.trim_start_matches('_'))).unwrap().1;
        let view = accessor.view().unwrap();
        let start = view.offset() + accessor.offset();
        let values: Vec<_> = blob[start..start + 4 * expected.len()]
            .as_chunks::<4>()
            .0
            .iter()
            .map(|b| f32::from_le_bytes(*b))
            .collect();
        assert_eq!(values, expected);
    }
}

#[test]
fn bounded_ingestion_and_export_reject_without_partial_growth() {
    let mut buffer = BoundedBuffer::new(4);
    buffer.push(b"abc").unwrap();
    assert!(buffer.push(b"de").is_err());
    assert_eq!(buffer.as_bytes(), b"abc");
    let data = export(ExportFormat::Glb);
    let limited = ParseOptions {
        limits: Limits {
            vertices: 3,
            ..Default::default()
        },
        ..options()
    };
    assert!(matches!(
        BufferMeshParser.parse(MeshFormat::Glb, &data.bytes, limited),
        Err(Error::ResourceLimit(_))
    ));
    assert!(
        BufferVisualizationExporter
            .export(
                &tetra(),
                &VertexFields::default(),
                ExportOptions {
                    format: ExportFormat::Glb,
                    compression: Compression::None,
                    maximum_bytes: 32
                }
            )
            .is_err()
    );
    let wrong = [1.0f32; 3];
    assert!(
        BufferVisualizationExporter
            .export(
                &tetra(),
                &VertexFields {
                    pressure_pa: Some(&wrong),
                    ..Default::default()
                },
                ExportOptions {
                    format: ExportFormat::Glb,
                    compression: Compression::None,
                    maximum_bytes: 100_000
                }
            )
            .is_err()
    );
}
