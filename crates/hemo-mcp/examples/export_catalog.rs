//! Write the same JSON-schema tool catalog served by tools/list.
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut stdout = std::io::stdout().lock();
    serde_json::to_writer_pretty(
        &mut stdout,
        &serde_json::json!({"tools":hemo_mcp::catalog::tools()}),
    )?;
    use std::io::Write;
    stdout.write_all(b"\n")?;
    Ok(())
}
