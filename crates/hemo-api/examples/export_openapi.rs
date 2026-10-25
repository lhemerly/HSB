//! Print the default-host contract; no server, credentials or filesystem state.
fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!(
        "{}",
        serde_json::to_string_pretty(&hemo_api::openapi::document(Default::default()))?
    );
    Ok(())
}
