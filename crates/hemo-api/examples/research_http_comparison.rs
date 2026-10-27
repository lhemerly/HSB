//! Local in-process HTTP budget comparison; synthetic fixture only.
use axum::{
    body::{Body, to_bytes},
    http::Request,
};
use hemo_api::{Api, ApiOptions, auth::StaticTokens};
use hemo_dataset::{DatasetRepository, FileCheckpoints, FileDataset, FileOutbox};
use hemo_lifecycle::{MonotonicClock, OwnerId};
use serde_json::{Value, json};
use std::{fs, path::Path, sync::Arc, time::Instant};
use tower::ServiceExt;

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 2 {
        return Err("usage: research_http_comparison OUTPUT_DIR".into());
    }
    let out = Path::new(&args[1]);
    fs::create_dir(out)?;
    let temp = tempfile::tempdir()?;
    let repository = Arc::new(FileDataset::open(temp.path().join("dataset"))?);
    let outbox = Arc::new(FileOutbox::open(temp.path().join("outbox"))?);
    let token = "synthetic-test-token-000000000000000000000000000000000000000000";
    let auth = StaticTokens::new(vec![(token.to_owned().into(), OwnerId::default())])?;
    let api = Api::new(
        repository.clone(),
        outbox,
        Arc::new(FileCheckpoints::open(temp.path().join("checkpoints"))?),
        Arc::new(auth),
        Arc::new(MonotonicClock::default()),
        ApiOptions::default(),
    )?;
    let mut rows = Vec::new();
    for attempts in [200_000, 250_000] {
        let mut manifest: Value = serde_json::from_str(include_str!(
            "../../../examples/synthetic-circuit-manifest.json"
        ))?;
        manifest["plan"]["integrator"]["maximum_attempts"] = json!(attempts);
        let input = serde_json::to_vec(&manifest)?;
        fs::write(out.join(format!("request-{attempts}.json")), &input)?;
        let typed = hemo_research::Manifest::parse(&input)?;
        fs::write(
            out.join(format!("normalized-{attempts}.json")),
            serde_json::to_vec(&typed)?,
        )?;
        let request = Request::builder()
            .method("POST")
            .uri("/v1/research/circuit-comparisons")
            .header("authorization", format!("Bearer {token}"))
            .header("content-type", "application/json")
            .body(Body::from(input))?;
        let begin = Instant::now();
        let response = api.router().oneshot(request).await?;
        let status = response.status().as_u16();
        let headers = json!({"content_type":response.headers().get("content-type").and_then(|x|x.to_str().ok()),
            "cache_control":response.headers().get("cache-control").and_then(|x|x.to_str().ok()),
            "data_policy":response.headers().get("x-hemo-data-policy").and_then(|x|x.to_str().ok())});
        let body = to_bytes(response.into_body(), 16 * 1024 * 1024).await?;
        fs::write(out.join(format!("response-{attempts}.json")), &body)?;
        rows.push(json!({"attempts":attempts,"status":status,"headers":headers,"wall_s":begin.elapsed().as_secs_f64()}));
    }
    let cases = repository.list(None, 100)?.len();
    let sessions = api.shutdown().await?.len();
    fs::write(
        out.join("metadata.json"),
        serde_json::to_vec_pretty(
            &json!({"runs":rows,"retained_cases":cases,"sessions":sessions}),
        )?,
    )?;
    Ok(())
}
