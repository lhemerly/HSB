//! Synthetic MCP stdio replay over an in-process duplex stream; no network.
use hemo_dataset::{DatasetRepository, FileCheckpoints, FileDataset, FileOutbox};
use hemo_lifecycle::{MonotonicClock, OwnerId, SessionOptions, SessionRegistry};
use hemo_mcp::{
    service::{Service, ServiceOptions},
    stdio,
};
use serde_json::{Value, json};
use std::{
    fs,
    path::Path,
    sync::Arc,
    time::{Duration, Instant},
};
use tokio::io::{AsyncBufReadExt, AsyncWriteExt, BufReader};

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 2 {
        return Err("usage: research_stdio_comparison OUTPUT_DIR".into());
    }
    let out = Path::new(&args[1]);
    fs::create_dir(out)?;
    let temp = tempfile::tempdir()?;
    let repository = Arc::new(FileDataset::open(temp.path().join("dataset"))?);
    let clock = Arc::new(MonotonicClock::default());
    let registry = Arc::new(SessionRegistry::new(
        repository.clone(),
        Arc::new(FileOutbox::open(temp.path().join("outbox"))?),
        Arc::new(FileCheckpoints::open(temp.path().join("checkpoints"))?),
        clock.clone(),
        SessionOptions::default(),
    )?);
    let service = Arc::new(
        Service::new(
            registry.clone(),
            OwnerId::default(),
            clock,
            ServiceOptions::default(),
        )
        .map_err(|_| "service init")?,
    );
    let (client, server) = tokio::io::duplex(1_000_000);
    let (read, mut write) = tokio::io::split(client);
    let (sr, sw) = tokio::io::split(server);
    let task = tokio::spawn(stdio::serve(
        sr,
        sw,
        service,
        stdio::Options::default(),
        std::future::pending(),
    ));
    let mut reader = BufReader::new(read);
    let initialize = json!({"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","capabilities":{},"clientInfo":{"name":"synthetic-replay","version":"1"}}});
    write
        .write_all(format!("{initialize}\n").as_bytes())
        .await?;
    let mut line = String::new();
    tokio::time::timeout(Duration::from_secs(120), reader.read_line(&mut line)).await??;
    let init: Value = serde_json::from_str(&line)?;
    if init["result"]["protocolVersion"] != "2025-06-18" {
        return Err("MCP initialization failed".into());
    }
    write
        .write_all(b"{\"jsonrpc\":\"2.0\",\"method\":\"notifications/initialized\"}\n")
        .await?;
    let mut rows = Vec::new();
    for (id, attempts) in [(2, 200_000), (3, 250_000)] {
        let mut manifest: Value = serde_json::from_str(include_str!(
            "../../../examples/synthetic-circuit-http-manifest.json"
        ))?;
        manifest["plan"]["integrator"]["maximum_attempts"] = json!(attempts);
        let request = json!({"jsonrpc":"2.0","id":id,"method":"tools/call","params":{"name":"compare_synthetic_circuits","arguments":manifest}});
        fs::write(
            out.join(format!("request-{attempts}.json")),
            serde_json::to_vec(&request)?,
        )?;
        let begin = Instant::now();
        write.write_all(format!("{request}\n").as_bytes()).await?;
        line.clear();
        tokio::time::timeout(Duration::from_secs(120), reader.read_line(&mut line)).await??;
        let response: Value = serde_json::from_str(&line)?;
        fs::write(
            out.join(format!("response-{attempts}.json")),
            line.as_bytes(),
        )?;
        rows.push(json!({"attempts":attempts,"response_id":response["id"],"is_error":response["result"]["isError"],"wall_s":begin.elapsed().as_secs_f64(),"response_bytes":line.len()}));
    }
    write.shutdown().await?;
    task.await??;
    let cases = repository.list(None, 100)?.len();
    let sessions = registry.close_all()?.len();
    fs::write(
        out.join("metadata.json"),
        serde_json::to_vec_pretty(
            &json!({"runs":rows,"retained_cases":cases,"sessions":sessions}),
        )?,
    )?;
    Ok(())
}
