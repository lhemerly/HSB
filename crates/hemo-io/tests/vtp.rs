use base64::Engine;
use hemo_geom::{Point3, TriangleMesh};
use hemo_io::{export::*, *};
use std::io::{Cursor, Write};

fn options() -> ParseOptions {
    ParseOptions {
        units: GeometryUnits::Metres,
        limits: Limits::default(),
    }
}
fn mesh() -> TriangleMesh {
    TriangleMesh::new(
        vec![
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        vec![[0, 1, 2]],
    )
    .unwrap()
}
fn xml(
    points: &str,
    connectivity: &str,
    offsets: &str,
    attributes: &str,
    appended: Option<&[u8]>,
) -> Vec<u8> {
    let mut data=format!("<VTKFile type=\"PolyData\" {attributes}><PolyData><Piece NumberOfPoints=\"3\" NumberOfPolys=\"1\"><Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" {points}</DataArray></Points><Polys><DataArray type=\"Int32\" Name=\"connectivity\" {connectivity}</DataArray><DataArray type=\"Int32\" Name=\"offsets\" {offsets}</DataArray></Polys></Piece></PolyData>").into_bytes();
    if let Some(appended) = appended {
        data.extend_from_slice(appended);
    }
    data.extend_from_slice(b"</VTKFile>");
    data
}
fn arrays(big: bool) -> [Vec<u8>; 3] {
    let points = [0.0f64, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0]
        .into_iter()
        .flat_map(|v| {
            if big {
                v.to_be_bytes()
            } else {
                v.to_le_bytes()
            }
        })
        .collect();
    let connectivity = [0i32, 1, 2]
        .into_iter()
        .flat_map(|v| {
            if big {
                v.to_be_bytes()
            } else {
                v.to_le_bytes()
            }
        })
        .collect();
    let offsets = if big {
        3i32.to_be_bytes().to_vec()
    } else {
        3i32.to_le_bytes().to_vec()
    };
    [points, connectivity, offsets]
}
fn binary(data: &[u8], big: bool) -> Vec<u8> {
    let mut out = if big {
        (data.len() as u32).to_be_bytes().to_vec()
    } else {
        (data.len() as u32).to_le_bytes().to_vec()
    };
    out.extend_from_slice(data);
    out
}

#[test]
fn vtp_ascii_and_both_binary_byte_orders() {
    let ascii = xml(
        "format=\"ascii\">0 0 0 1 0 0 0 1 0",
        "format=\"ascii\">0 1 2",
        "format=\"ascii\">3",
        "",
        None,
    );
    assert_eq!(
        BufferMeshParser
            .parse(MeshFormat::Vtp, &ascii, options())
            .unwrap()
            .surface_area_m2(),
        0.5
    );
    for big in [false, true] {
        let encoded = arrays(big).map(|a| {
            format!(
                "format=\"binary\">{}",
                base64::engine::general_purpose::STANDARD.encode(binary(&a, big))
            )
        });
        let data = xml(
            &encoded[0],
            &encoded[1],
            &encoded[2],
            if big {
                "byte_order=\"BigEndian\""
            } else {
                "byte_order=\"LittleEndian\""
            },
            None,
        );
        assert_eq!(
            BufferMeshParser
                .parse(MeshFormat::Vtp, &data, options())
                .unwrap()
                .surface_area_m2(),
            0.5
        );
    }
}

#[test]
fn appended_offsets_are_file_offsets_for_base64_and_raw_binary() {
    for encoded in [false, true] {
        let mut appended = format!(
            "<AppendedData encoding=\"{}\">_",
            if encoded { "base64" } else { "raw" }
        )
        .into_bytes();
        let begin = appended.len();
        let mut attributes = Vec::new();
        for array in arrays(false) {
            attributes.push(format!(
                "format=\"appended\" offset=\"{}\">",
                appended.len() - begin
            ));
            let array = binary(&array, false);
            if encoded {
                appended.extend_from_slice(
                    base64::engine::general_purpose::STANDARD
                        .encode(array)
                        .as_bytes(),
                );
            } else {
                appended.extend_from_slice(&array);
            }
        }
        appended.extend_from_slice(b"\n</AppendedData>");
        let data = xml(
            &attributes[0],
            &attributes[1],
            &attributes[2],
            "byte_order=\"LittleEndian\"",
            Some(&appended),
        );
        assert_eq!(
            BufferMeshParser
                .parse(MeshFormat::Vtp, &data, options())
                .unwrap()
                .surface_area_m2(),
            0.5
        );
    }
}

#[test]
fn compressed_export_is_readable_by_independent_vtkio_with_fields() {
    let pressure = [10000.0f32, 11000.0, 12000.0];
    let wss = [[1.0f32, 2.0, 3.0]; 3];
    let data = BufferVisualizationExporter
        .export(
            &mesh(),
            &VertexFields {
                pressure_pa: Some(&pressure),
                wss_pa: Some(&wss),
                ..Default::default()
            },
            ExportOptions {
                format: ExportFormat::Vtp,
                compression: Compression::None,
                maximum_bytes: 100_000,
            },
        )
        .unwrap();
    let parsed = BufferMeshParser
        .parse(MeshFormat::Vtp, &data.bytes, options())
        .unwrap();
    assert_eq!(parsed.surface_area_m2(), 0.5);
    let vtk = vtkio::Vtk::parse_xml(Cursor::new(&data.bytes)).unwrap();
    let vtkio::model::DataSet::PolyData { pieces, .. } = vtk.data else {
        panic!("wrong dataset")
    };
    let vtkio::model::Piece::Inline(piece) = &pieces[0] else {
        panic!("wrong piece")
    };
    assert_eq!(piece.num_points(), 3);
    assert_eq!(piece.num_polys(), 1);
    let vtkio::model::Attribute::DataArray(array) = piece
        .data
        .point
        .iter()
        .find(|a| a.name() == "pressure_pa")
        .unwrap()
    else {
        panic!("wrong attribute")
    };
    assert_eq!(array.data, vtkio::model::IOBuffer::F32(pressure.to_vec()));
}

#[test]
fn separately_padded_compression_header_and_payload_are_supported() {
    let mut encoded = Vec::new();
    for raw in arrays(false) {
        let mut compressor =
            flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
        compressor.write_all(&raw).unwrap();
        let compressed = compressor.finish().unwrap();
        let header = [
            1u32,
            raw.len() as u32,
            raw.len() as u32,
            compressed.len() as u32,
        ]
        .into_iter()
        .flat_map(u32::to_le_bytes)
        .collect::<Vec<_>>();
        encoded.push(format!(
            "format=\"binary\">{}{}",
            base64::engine::general_purpose::STANDARD.encode(header),
            base64::engine::general_purpose::STANDARD.encode(compressed)
        ));
    }
    let data = xml(
        &encoded[0],
        &encoded[1],
        &encoded[2],
        "compressor=\"vtkZLibDataCompressor\"",
        None,
    );
    assert_eq!(
        BufferMeshParser
            .parse(MeshFormat::Vtp, &data, options())
            .unwrap()
            .surface_area_m2(),
        0.5
    );
}

#[test]
fn rejects_inflation_bombs_external_pieces_and_dtds() {
    let header = [1u32, u32::MAX, u32::MAX, 0]
        .into_iter()
        .flat_map(u32::to_le_bytes)
        .collect::<Vec<_>>();
    let points = format!(
        "format=\"binary\">{}",
        base64::engine::general_purpose::STANDARD.encode(header)
    );
    let bomb = xml(
        &points,
        "format=\"ascii\">0 1 2",
        "format=\"ascii\">3",
        "compressor=\"vtkZLibDataCompressor\"",
        None,
    );
    assert!(
        BufferMeshParser
            .parse(MeshFormat::Vtp, &bomb, options())
            .is_err()
    );
    let external=b"<VTKFile type=\"PolyData\"><PolyData><Piece Source=\"/etc/passwd\"/></PolyData></VTKFile>";
    assert!(
        BufferMeshParser
            .parse(MeshFormat::Vtp, external, options())
            .is_err()
    );
    let dtd=b"<!DOCTYPE VTKFile [<!ENTITY x SYSTEM 'file:///etc/passwd'>]><VTKFile type=\"PolyData\">&x;</VTKFile>";
    assert!(
        BufferMeshParser
            .parse(MeshFormat::Vtp, dtd, options())
            .is_err()
    );
}

#[test]
fn multiblock_compression_roundtrips_large_mesh_coordinates() {
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    for y in 0..41 {
        for x in 0..41 {
            vertices.push(Point3::new(x as f64 * 0.001, y as f64 * 0.001, 0.0));
        }
    }
    for y in 0..40 {
        for x in 0..40 {
            let a = y * 41 + x;
            triangles.extend([[a, a + 1, a + 42], [a, a + 42, a + 41]]);
        }
    }
    let original = TriangleMesh::new(vertices, triangles).unwrap();
    let export = BufferVisualizationExporter
        .export(
            &original,
            &VertexFields::default(),
            ExportOptions {
                format: ExportFormat::Vtp,
                compression: Compression::None,
                maximum_bytes: 1_000_000,
            },
        )
        .unwrap();
    let imported = BufferMeshParser
        .parse(MeshFormat::Vtp, &export.bytes, options())
        .unwrap();
    assert_eq!(original.vertices().len(), imported.vertices().len());
    assert_eq!(original.triangles().len(), imported.triangles().len());
    assert!((original.surface_area_m2() - imported.surface_area_m2()).abs() < 1e-15);
    for point in original.vertices() {
        assert!(imported.vertices().contains(point));
    }
}
