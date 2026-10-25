use schemars::{Schema, SchemaGenerator};
use serde_json::json;
pub fn mesh_format_schema(_: &mut SchemaGenerator) -> Schema {
    // Serialize the IO variants themselves; the IO crate needs no schema dependency.
    use hemo_io::MeshFormat::*;
    json!({"type":"string","enum":[Stl,Ply,Vtp,Gltf,Glb]})
        .try_into()
        .unwrap()
}
pub fn geometry_units_schema(_: &mut SchemaGenerator) -> Schema {
    use hemo_io::GeometryUnits::*;
    json!({"type":"string","enum":[Metres,Millimetres]})
        .try_into()
        .unwrap()
}
