use base64::Engine;
use hemo_core::Error;
use hemo_geom::volume::VolumeLimits;
use hemo_io::vtu::*;
use std::io::Write;

fn ascii() -> String {
    r#"<VTKFile type="UnstructuredGrid"><UnstructuredGrid><Piece NumberOfPoints="4" NumberOfCells="1">
    <Points><DataArray type="Float64" NumberOfComponents="3">0 0 0 10 0 0 0 10 0 0 0 10</DataArray></Points>
    <Cells><DataArray type="Int32" Name="connectivity">0 1 2 3</DataArray>
    <DataArray type="Int32" Name="offsets">4</DataArray><DataArray type="UInt8" Name="types">10</DataArray></Cells>
    <PointData><DataArray type="Float64" Name="pressure">100 101 102 103</DataArray>
    <DataArray type="Float32" Name="velocity" NumberOfComponents="3">0 0 0 1 0 0 0 2 0 0 0 3</DataArray>
    <DataArray type="Int64" Name="GlobalNodeID">7 9 11 15</DataArray></PointData>
    </Piece></UnstructuredGrid></VTKFile>"#.to_owned()
}
fn requests() -> [PointArrayRequest<'static>; 3] {
    [
        PointArrayRequest {
            name: "velocity",
            components: 3,
        },
        PointArrayRequest {
            name: "pressure",
            components: 1,
        },
        PointArrayRequest {
            name: "GlobalNodeID",
            components: 1,
        },
    ]
}
fn read(s: &str) -> hemo_core::Result<TetrahedralSource> {
    read_tetrahedral(s.as_bytes(), &requests(), VtuLimits::default(), || false)
}

#[test]
fn tetrahedral_time_is_retained_and_malformed_time_rejects() {
    let timed = ascii().replace("<UnstructuredGrid>", "<UnstructuredGrid><FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\">0.125</DataArray></FieldData>");
    assert_eq!(read(&timed).unwrap().time_value_source_units(), Some(0.125));
    assert_eq!(read(&ascii()).unwrap().time_value_source_units(), None);
    assert!(read(&timed.replace(">0.125</DataArray>", ">NaN</DataArray>")).is_err());
    assert!(read(&timed.replace("NumberOfTuples=\"1\"", "NumberOfTuples=\"2\"")).is_err());
}

#[test]
fn cell_vectors_keep_their_association_order_and_units() {
    let vtk = r#"<VTKFile type="UnstructuredGrid"><UnstructuredGrid><Piece NumberOfPoints="5" NumberOfCells="2"><Points><DataArray type="Float64" NumberOfComponents="3">0 0 0 1 0 0 0 1 0 0 0 1 1 1 1</DataArray></Points><Cells><DataArray type="Int32" Name="connectivity">0 1 2 3 1 2 3 4</DataArray><DataArray type="Int32" Name="offsets">4 8</DataArray><DataArray type="UInt8" Name="types">10 10</DataArray></Cells><PointData><DataArray type="Float64" Name="FIB_DIR" NumberOfComponents="3">0 0 1 0 0 1 0 0 1 0 0 1 0 0 1</DataArray></PointData><CellData><DataArray type="Float64" Name="FIB_DIR" NumberOfComponents="3">1 0 0 0 1 0</DataArray></CellData></Piece></UnstructuredGrid></VTKFile>"#;
    let requested = [PointArrayRequest {
        name: "FIB_DIR",
        components: 3,
    }];
    let decode = |s: &str| {
        read_tetrahedral_with_cell_arrays(
            s.as_bytes(),
            &[],
            &requested,
            VtuLimits::default(),
            || false,
        )
    };
    let source = decode(vtk).unwrap();
    assert_eq!(source.cells(), &[[0, 1, 2, 3], [1, 2, 3, 4]]);
    assert!(source.point_arrays().is_empty());
    assert_eq!(source.cell_arrays()[0].values(), &[1., 0., 0., 0., 1., 0.]);
    let imported = source
        .into_si(0.001, VolumeLimits::default(), || false)
        .unwrap();
    assert_eq!(imported.mesh.vertices_m()[1].x, 0.001);
    assert_eq!(
        imported.cell_arrays()[0].values(),
        &[1., 0., 0., 0., 1., 0.]
    );
    assert_eq!(
        read_tetrahedral(vtk.as_bytes(), &requested, VtuLimits::default(), || false)
            .unwrap()
            .point_arrays()[0]
            .values()
            .len(),
        15
    );
    for changed in [vtk.replace("1 0 0 0 1 0</DataArray>","1 0 0 0 1</DataArray>"),vtk.replace("1 0 0 0 1 0</DataArray>","NaN 0 0 0 1 0</DataArray>"),vtk.replace("<CellData>","<CellData><DataArray type=\"Float64\" Name=\"FIB_DIR\" NumberOfComponents=\"3\">0 0 1 0 0 1</DataArray>")] {assert!(decode(&changed).is_err());}
    assert!(
        read_tetrahedral_with_cell_arrays(
            vtk.as_bytes(),
            &requested,
            &requested,
            VtuLimits {
                selected_arrays: 1,
                ..VtuLimits::default()
            },
            || false
        )
        .is_err()
    );
}

#[test]
fn solid_face_complex_requires_explicit_entrypoint_and_keeps_source_identity() {
    let data = r#"<VTKFile type="UnstructuredGrid"><UnstructuredGrid><Piece NumberOfPoints="6" NumberOfCells="2"><Points><DataArray type="Float64" NumberOfComponents="3">0 0 0 1 0 0 0 1 0 0 0 1 0 -1 0 0 0 -1</DataArray></Points><Cells><DataArray type="Int32" Name="connectivity">0 1 2 3 0 1 4 5</DataArray><DataArray type="Int32" Name="offsets">4 8</DataArray><DataArray type="UInt8" Name="types">10 10</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>"#;
    let decode = || read_tetrahedral(data.as_bytes(), &[], VtuLimits::default(), || false).unwrap();
    assert!(
        decode()
            .into_si(1., VolumeLimits::default(), || false)
            .is_err()
    );
    let volume = decode()
        .into_si_solid_face_complex(0.01, VolumeLimits::default(), || false)
        .unwrap();
    assert_eq!(volume.mesh.cells(), &[[0, 1, 2, 3], [0, 1, 4, 5]]);
    assert_eq!(volume.mesh.vertices_m()[4].y, -0.01);
    assert!(
        decode()
            .into_si_solid_face_complex(f64::NAN, VolumeLimits::default(), || false)
            .is_err()
    );
}

#[test]
fn h8_is_a_separate_decoder_with_checked_topology_and_source_time() {
    let data = r#"<VTKFile type="UnstructuredGrid"><UnstructuredGrid><FieldData><DataArray type="Float64" Name="TimeValue" NumberOfTuples="1">20</DataArray></FieldData><Piece NumberOfPoints="8" NumberOfCells="1"><Points><DataArray type="Float64" NumberOfComponents="3">0 0 0 1 0 0 1 1 0 0 1 0 0 0 1 1 0 1 1 1 1 0 1 1</DataArray></Points><Cells><DataArray type="Int32" Name="connectivity">0 1 2 3 4 5 6 7</DataArray><DataArray type="Int32" Name="offsets">8</DataArray><DataArray type="UInt8" Name="types">12</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>"#;
    let decode = |s: &str| read_hexahedral(s.as_bytes(), &[], VtuLimits::default(), || false);
    let source = decode(data).unwrap();
    assert_eq!(source.cells(), &[[0, 1, 2, 3, 4, 5, 6, 7]]);
    assert_eq!(source.time_value_source_units(), Some(20.0));
    assert!(read_tetrahedral(data.as_bytes(), &[], VtuLimits::default(), || false).is_err());
    for (old, new) in [
        ("0 1 2 3 4 5 6 7", "0 1 2 3 4 5 6 6"),
        ("offsets\">8", "offsets\">4"),
        ("types\">12", "types\">10"),
        ("NumberOfTuples=\"1\"", "NumberOfTuples=\"2\""),
        (">20</DataArray>", ">NaN</DataArray>"),
    ] {
        assert!(decode(&data.replace(old, new)).is_err(), "{old}");
    }
}

#[test]
fn explicit_si_admission_preserves_order_and_does_not_scale_fields() {
    let source = read(&ascii()).unwrap();
    assert_eq!(source.positions_source_units()[1], [10.0, 0.0, 0.0]);
    assert_eq!(source.cells(), &[[0, 1, 2, 3]]);
    let volume = source
        .into_si(0.01, VolumeLimits::default(), || false)
        .unwrap();
    assert!((volume.mesh.cell_geometry()[0].volume_m3() - 1e-3 / 6.0).abs() < 1e-18);
    assert_eq!(volume.mesh.vertices_m()[1].x, 0.1);
    assert_eq!(volume.point_arrays()[0].name(), "velocity");
    assert_eq!(volume.point_arrays()[0].components(), 3);
    assert_eq!(
        volume.point_arrays()[1].values(),
        &[100.0, 101.0, 102.0, 103.0]
    );
    assert_eq!(volume.point_arrays()[2].values(), &[7.0, 9.0, 11.0, 15.0]);
    assert_eq!(volume.mesh.boundary_faces().len(), 4);
}

#[test]
fn rejects_missing_duplicate_or_wrong_shape_fields() {
    for s in [
        ascii().replace("Name=\"pressure\"", "Name=\"absent\""),
        ascii().replace("100 101 102 103", "100 101 102"),
        ascii().replace(
            "Name=\"pressure\"",
            "Name=\"pressure\" NumberOfComponents=\"2\"",
        ),
        ascii().replace(
            "</PointData>",
            "<DataArray type=\"Float64\" Name=\"pressure\">1 2 3 4</DataArray></PointData>",
        ),
    ] {
        assert!(read(&s).is_err());
    }
    let duplicate = [requests()[1], requests()[1]];
    assert!(
        read_tetrahedral(ascii().as_bytes(), &duplicate, VtuLimits::default(), || {
            false
        })
        .is_err()
    );
}

#[test]
fn rejects_nonfinite_and_lossy_integer_fields() {
    for values in ["NaN 101 102 103", "inf 101 102 103"] {
        assert!(read(&ascii().replace("100 101 102 103", values)).is_err());
    }
    for id in ["9007199254740993", "-9007199254740993"] {
        assert!(read(&ascii().replace("7 9 11 15", &format!("{id} 9 11 15"))).is_err());
    }
    assert!(read(&ascii().replace("7 9 11 15", "9007199254740992 9 11 15")).is_ok());
}

#[test]
fn rejects_wrong_cells_indices_offsets_and_cardinality() {
    for (from, to) in [
        ("types\">10", "types\">12"),
        ("0 1 2 3", "0 1 2 4"),
        ("0 1 2 3", "0 1 2 2"),
        ("offsets\">4", "offsets\">3"),
        ("NumberOfCells=\"1\"", "NumberOfCells=\"2\""),
        ("NumberOfPoints=\"4\"", "NumberOfPoints=\"5\""),
    ] {
        assert!(read(&ascii().replace(from, to)).is_err(), "{from} -> {to}");
    }
}

#[test]
fn rejects_multiple_pieces_external_references_and_entities() {
    for s in [
        ascii().replace(
            "</UnstructuredGrid>",
            "<Piece NumberOfPoints=\"0\" NumberOfCells=\"0\"/></UnstructuredGrid>",
        ),
        ascii().replace("<Piece ", "<Piece Source=\"file:///sensitive\" "),
        format!(
            "<!DOCTYPE VTKFile [<!ENTITY x SYSTEM 'https://invalid/'>]>{}",
            ascii()
        ),
    ] {
        assert!(read(&s).is_err());
    }
}

#[test]
fn enforces_independent_input_decode_geometry_and_selection_limits() {
    let data = ascii();
    for limits in [
        VtuLimits {
            input_bytes: data.len() - 1,
            ..Default::default()
        },
        VtuLimits {
            decoded_bytes: 128,
            ..Default::default()
        },
        VtuLimits {
            vertices: 3,
            ..Default::default()
        },
        VtuLimits {
            cells: 0,
            ..Default::default()
        },
        VtuLimits {
            selected_arrays: 2,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            read_tetrahedral(data.as_bytes(), &requests(), limits, || false),
            Err(Error::ResourceLimit(_))
        ));
    }
}

#[test]
fn cancellation_and_geometric_admission_are_separate_from_decode() {
    assert!(matches!(
        read_tetrahedral(ascii().as_bytes(), &[], VtuLimits::default(), || true),
        Err(Error::Cancelled)
    ));
    for scale in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(
            read(&ascii())
                .unwrap()
                .into_si(scale, VolumeLimits::default(), || false)
                .is_err()
        );
    }
    assert!(matches!(
        read(&ascii())
            .unwrap()
            .into_si(1.0, VolumeLimits::default(), || true),
        Err(Error::Cancelled)
    ));
    let flat = ascii().replace("0 0 10</DataArray>", "0 0 0</DataArray>");
    assert!(
        read(&flat)
            .unwrap()
            .into_si(0.01, VolumeLimits::default(), || false)
            .is_err()
    );
}

fn binary_fixture(big: bool, compressed: bool, base64: bool, header64: bool) -> Vec<u8> {
    let mut appended = Vec::new();
    let word = |n: u64| -> Vec<u8> {
        match (big, header64) {
            (true, true) => n.to_be_bytes().to_vec(),
            (false, true) => n.to_le_bytes().to_vec(),
            (true, false) => (n as u32).to_be_bytes().to_vec(),
            (false, false) => (n as u32).to_le_bytes().to_vec(),
        }
    };
    let mut array = |kind: &str, name: &str, components: usize, raw: Vec<u8>| {
        let offset = appended.len();
        let mut block = Vec::new();
        if compressed {
            // Deliberately cross scalar boundaries to exercise multiblock assembly.
            let chunks: Vec<_> = raw.chunks(13).collect();
            block.extend(word(chunks.len() as u64));
            block.extend(word(13));
            block.extend(word((raw.len() % 13) as u64));
            let compressed: Vec<_> = chunks
                .iter()
                .map(|b| {
                    let mut z =
                        flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
                    z.write_all(b).unwrap();
                    z.finish().unwrap()
                })
                .collect();
            for b in &compressed {
                block.extend(word(b.len() as u64));
            }
            for b in compressed {
                block.extend(b);
            }
        } else {
            block.extend(word(raw.len() as u64));
            block.extend(raw);
        }
        if base64 {
            appended.extend(
                base64::engine::general_purpose::STANDARD
                    .encode(block)
                    .bytes(),
            );
        } else {
            appended.extend(block);
        }
        format!(
            "<DataArray type=\"{kind}\" Name=\"{name}\" NumberOfComponents=\"{components}\" format=\"appended\" offset=\"{offset}\"/>"
        )
    };
    let points = [
        0.0_f64, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0,
    ]
    .into_iter()
    .flat_map(|n| {
        if big {
            n.to_be_bytes()
        } else {
            n.to_le_bytes()
        }
    })
    .collect();
    let points = array("Float64", "Points", 3, points);
    let c = array(
        "Int32",
        "connectivity",
        1,
        [0_i32, 1, 2, 3]
            .into_iter()
            .flat_map(|n| {
                if big {
                    n.to_be_bytes()
                } else {
                    n.to_le_bytes()
                }
            })
            .collect(),
    );
    let e = array(
        "Int32",
        "offsets",
        1,
        if big {
            4_i32.to_be_bytes().to_vec()
        } else {
            4_i32.to_le_bytes().to_vec()
        },
    );
    let t = array("UInt8", "types", 1, vec![10]);
    let p = array(
        "Float64",
        "pressure",
        1,
        [100.0_f64, 101.0, 102.0, 103.0]
            .into_iter()
            .flat_map(|n| {
                if big {
                    n.to_be_bytes()
                } else {
                    n.to_le_bytes()
                }
            })
            .collect(),
    );
    let mut out=format!("<VTKFile type=\"UnstructuredGrid\" byte_order=\"{}\" header_type=\"{}\" {}><UnstructuredGrid><Piece NumberOfPoints=\"4\" NumberOfCells=\"1\"><Points>{points}</Points><Cells>{c}{e}{t}</Cells><PointData>{p}</PointData></Piece></UnstructuredGrid><AppendedData encoding=\"{}\">_",if big{"BigEndian"}else{"LittleEndian"},if header64{"UInt64"}else{"UInt32"},if compressed{"compressor=\"vtkZLibDataCompressor\""}else{""},if base64{"base64"}else{"raw"}).into_bytes();
    out.extend(appended);
    out.extend(b"\n</AppendedData></VTKFile>");
    out
}

#[test]
fn endian_header_encoding_and_multiblock_compression_matrix() {
    for big in [false, true] {
        for compressed in [false, true] {
            for base64 in [false, true] {
                for header64 in [false, true] {
                    let data = binary_fixture(big, compressed, base64, header64);
                    let source =
                        read_tetrahedral(&data, &[requests()[1]], VtuLimits::default(), || false)
                            .unwrap();
                    assert_eq!(
                        source.positions_source_units(),
                        read(&ascii()).unwrap().positions_source_units()
                    );
                    assert_eq!(source.cells(), &[[0, 1, 2, 3]]);
                    assert_eq!(
                        source.point_arrays()[0].values(),
                        &[100.0, 101.0, 102.0, 103.0]
                    );
                }
            }
        }
    }
}

#[test]
fn independent_vtkio_agrees_on_uncompressed_appended_volume() {
    let data = binary_fixture(false, false, true, false);
    let ours = read_tetrahedral(&data, &[requests()[1]], VtuLimits::default(), || false).unwrap();
    let vtk = vtkio::Vtk::parse_xml(std::io::Cursor::new(&data)).unwrap();
    let vtkio::model::DataSet::UnstructuredGrid { pieces, .. } = vtk.data else {
        panic!("dataset")
    };
    let vtkio::model::Piece::Inline(piece) = &pieces[0] else {
        panic!("piece")
    };
    assert_eq!(
        piece.points.clone().into_vec::<f64>().unwrap(),
        ours.positions_source_units()
            .iter()
            .flatten()
            .copied()
            .collect::<Vec<_>>()
    );
    assert_eq!(piece.cells.types, vec![vtkio::model::CellType::Tetra]);
}

#[test]
fn rejects_corrupted_truncated_compressed_payloads() {
    let data = binary_fixture(false, true, false, false);
    let start = data.windows(2).position(|w| w == b">_").unwrap() + 2;
    for (offset, value) in [
        (start, 255),
        (start + 4, 0),
        (start + 12, 255),
        (start + 16, 0),
    ] {
        let mut bad = data.clone();
        bad[offset] = value;
        assert!(read_tetrahedral(&bad, &[requests()[1]], VtuLimits::default(), || false).is_err());
    }
    let mut bad = data.clone();
    bad.drain(start + 10..start + 15);
    assert!(read_tetrahedral(&bad, &[requests()[1]], VtuLimits::default(), || false).is_err());
}
