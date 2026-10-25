//! Reproducible synthetic loopback HTTP + WebSocket workflow. No external host.
#[allow(dead_code)]
#[path = "../../hemo-lifecycle/tests/common/mod.rs"]
mod common;
use axum::http::Request;
use futures_util::{SinkExt, StreamExt};
use hemo_api::{Api, ApiOptions, auth::StaticTokens, stream::StreamOptions};
use hemo_dataset::{DatasetRepository, FileDataset, FileOutbox};
use hemo_lifecycle::{MonotonicClock, OwnerId};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    io::{Read, Write},
    path::PathBuf,
    sync::Arc,
    time::{Duration, Instant},
};
use tokio_tungstenite::{
    MaybeTlsStream, WebSocketStream,
    tungstenite::{Message, client::IntoClientRequest},
};
use uuid::Uuid;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;
type Socket = WebSocketStream<MaybeTlsStream<tokio::net::TcpStream>>;

async fn http(
    address: std::net::SocketAddr,
    token: Option<String>,
    method: &'static str,
    path: String,
    body: Option<Value>,
) -> Result<Value> {
    tokio::task::spawn_blocking(move || -> Result<Value> {
        let mut socket=std::net::TcpStream::connect_timeout(&address,Duration::from_secs(5))?;
        socket.set_read_timeout(Some(Duration::from_secs(30)))?;
        socket.set_write_timeout(Some(Duration::from_secs(5)))?;
        let body=body.map_or_else(String::new,|b|b.to_string());
        let authorization=token.map_or_else(String::new,|t|format!("Authorization: Bearer {t}\r\n"));
        let request=format!("{method} {path} HTTP/1.1\r\nHost: {address}\r\nConnection: close\r\n{authorization}Content-Type: application/json\r\nContent-Length: {}\r\n\r\n{body}",body.len());
        socket.write_all(request.as_bytes())?;
        let mut bytes=Vec::new(); socket.take(16_000_000).read_to_end(&mut bytes)?;
        let split=bytes.windows(4).position(|w|w==b"\r\n\r\n").ok_or("invalid HTTP response")?;
        let head=std::str::from_utf8(&bytes[..split])?;
        if !head.starts_with("HTTP/1.1 200 ") { return Err("HTTP operation did not return 200".into()); }
        let length=head.lines().find_map(|l| {let (k,v)=l.split_once(':')?; k.eq_ignore_ascii_case("content-length").then_some(v.trim())}).ok_or("expected sized HTTP response")?.parse::<usize>()?;
        if bytes.len()-split-4!=length { return Err("HTTP body length mismatch".into()); }
        Ok(serde_json::from_slice(&bytes[split+4..])?)
    }).await?
}
async fn event(socket: &mut Socket) -> Result<Value> {
    tokio::time::timeout(Duration::from_secs(10), async {
        loop {
            match socket.next().await.ok_or("stream ended early")?? {
                Message::Text(text) => return Ok(serde_json::from_str(&text)?),
                Message::Pong(_) => {}
                _ => return Err("unexpected stream message".into()),
            }
        }
    })
    .await?
}
#[tokio::main]
async fn main() -> Result<()> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args.len() != 1 {
        return Err("usage: stream_workflow <new-output-directory>".into());
    }
    let directory = PathBuf::from(&args[0]);
    if directory.exists() {
        return Err("output directory must not already exist".into());
    }
    let repository = Arc::new(FileDataset::open(directory.join("dataset"))?);
    let outbox = Arc::new(FileOutbox::open(directory.join("outbox"))?);
    let owner = OwnerId::default();
    let token = format!("{}{}", Uuid::new_v4().simple(), Uuid::new_v4().simple());
    let auth = StaticTokens::new(vec![(token.clone().into(), owner)])?;
    let options = StreamOptions {
        buffered_frames: 16,
        frames_per_packet: 4,
        ..Default::default()
    };
    let api = Api::new(
        repository.clone(),
        outbox,
        Arc::new(hemo_dataset::FileCheckpoints::open(
            directory.join("checkpoints"),
        )?),
        Arc::new(auth),
        Arc::new(MonotonicClock::default()),
        ApiOptions {
            stream: options,
            ..Default::default()
        },
    )?;
    let twin = api
        .registry()
        .insert(owner, common::twin(), common::context())?;
    let listener = tokio::net::TcpListener::bind("127.0.0.1:0").await?;
    let address = listener.local_addr()?;
    let (stop, stopped) = tokio::sync::oneshot::channel();
    let router = api.router();
    let server = tokio::spawn(async move {
        axum::serve(listener, router)
            .with_graceful_shutdown(async {
                let _ = stopped.await;
            })
            .await
    });
    let mut request: Request<()> =
        format!("ws://{address}/v1/twins/{twin}/stream").into_client_request()?;
    let ticket = http(
        address,
        Some(token.clone()),
        "POST",
        format!("/v1/twins/{twin}/stream-ticket"),
        None,
    )
    .await?;
    let protocols = ticket["protocols"]
        .as_array()
        .ok_or("missing ticket protocols")?
        .iter()
        .map(|v| v.as_str().ok_or("invalid protocol"))
        .collect::<std::result::Result<Vec<_>, _>>()?
        .join(", ");
    request
        .headers_mut()
        .insert("sec-websocket-protocol", protocols.parse()?);
    let (mut socket, response) = tokio_tungstenite::connect_async(request).await?;
    if response.status() != 101 {
        return Err("WebSocket handshake failed".into());
    }
    if response
        .headers()
        .get("sec-websocket-protocol")
        .and_then(|v| v.to_str().ok())
        != Some("hemo.waveforms.v1")
    {
        return Err("unexpected negotiated protocol".into());
    }
    let hello = event(&mut socket).await?;
    let started = Instant::now();
    let simulation = http(
        address,
        Some(token.clone()),
        "POST",
        format!("/v1/twins/{twin}/simulate"),
        Some(json!({"solver":"wave1d","duration_seconds":0.5,"sample_interval_seconds":0.0001})),
    );
    let receive = async {
        let mut packets = Vec::new();
        loop {
            let packet = event(&mut socket).await?;
            if packet["type"] == "waveforms" {
                let complete = packet["complete"] == true;
                packets.push(json!({"received_elapsed_seconds":started.elapsed().as_secs_f64(),"packet":packet}));
                if complete {
                    return Ok::<_, Box<dyn std::error::Error + Send + Sync>>(packets);
                }
            }
        }
    };
    let (run, packets) = tokio::try_join!(simulation, receive)?;
    let mut canonical = Vec::new();
    let mut offset = 0usize;
    loop {
        let page = http(
            address,
            Some(token.clone()),
            "GET",
            format!(
                "/v1/twins/{twin}/result?limit=256&offset={offset}&run_id={}",
                run["run_id"].as_str().ok_or("run ID missing")?
            ),
            None,
        )
        .await?;
        canonical.extend(
            page["frames"]
                .as_array()
                .ok_or("frames missing")?
                .iter()
                .cloned(),
        );
        let Some(next) = page["next_offset"].as_u64() else {
            break;
        };
        offset = next as usize;
    }
    let mut next = 0usize;
    let mut sent = 0usize;
    let mut skipped = 0usize;
    for (sequence, entry) in packets.iter().enumerate() {
        let packet = &entry["packet"];
        if packet["identity"]["run_id"] != run["run_id"]
            || packet["packet_sequence"] != sequence + 1
        {
            return Err("stream identity/sequence mismatch".into());
        }
        let frames = packet["frames"].as_array().ok_or("stream frames missing")?;
        let gap = frames.first().map_or(0, |f| {
            f["frame_index"].as_u64().expect("frame index") as usize - next
        });
        if packet["skipped_source_frames"] != gap {
            return Err("incorrect gap count".into());
        }
        skipped += gap;
        for f in frames {
            let index = f["frame_index"].as_u64().ok_or("frame index missing")? as usize;
            if canonical.get(index) != Some(&f["sample"]) || index < next {
                return Err("stream/canonical sample mismatch".into());
            }
            next = index + 1;
            sent += 1;
        }
    }
    let last = &packets.last().ok_or("no packets")?["packet"];
    if next != canonical.len()
        || sent + skipped != canonical.len()
        || last["run_status"] != "committed"
        || last["committed_generation"] != run["generation"]
    {
        return Err("missing committed stream completion".into());
    }
    let close = http(
        address,
        Some(token.clone()),
        "DELETE",
        format!("/v1/twins/{twin}"),
        None,
    )
    .await?;
    loop {
        let message = event(&mut socket).await?;
        if message["type"] == "session_closed" {
            break;
        }
    }
    let close_frame = tokio::time::timeout(Duration::from_secs(3), socket.next())
        .await?
        .ok_or("missing close frame")??;
    if !matches!(close_frame, Message::Close(_)) {
        return Err("stream did not close".into());
    }
    socket.flush().await?;
    let receipt = &close["state"]["receipt"];
    let case_id = Uuid::parse_str(receipt["case_id"].as_str().ok_or("missing case ID")?)?;
    let bytes = repository.get_json(case_id)?;
    let public: Value = serde_json::from_slice(&bytes)?;
    let downloaded = http(
        address,
        None,
        "GET",
        format!("/v1/dataset/cases/{case_id}"),
        None,
    )
    .await?;
    if downloaded != public
        || receipt["sha256"] != format!("{:x}", Sha256::digest(&bytes))
        || receipt["bytes"] != bytes.len()
    {
        return Err("dataset receipt mismatch".into());
    }
    if [twin.to_string(), owner.as_uuid().to_string(), token]
        .iter()
        .any(|s| String::from_utf8_lossy(&bytes).contains(s))
    {
        return Err("identity leaked into public case".into());
    }
    api.shutdown().await?;
    let _ = stop.send(());
    tokio::time::timeout(Duration::from_secs(3), server).await???;
    let packet_bytes = serde_json::to_vec_pretty(&packets)?;
    let canonical_bytes = serde_json::to_vec(&canonical)?;
    std::fs::write(directory.join("packets.json"), &packet_bytes)?;
    std::fs::write(directory.join("canonical-frames.json"), &canonical_bytes)?;
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema":"hemo-stream-workflow-v1","data_kind":"synthetic","external_publication":false,
        "rest_transport":"loopback_tcp_http1","waveform_transport":"loopback_tcp_websocket","authentication":"single_use_stream_ticket","hello":hello,
            "run":run,"canonical_frames":canonical.len(),"delivered_frames":sent,"skipped_source_frames":skipped,
            "packets":packets.len(),"provisional_packets":packets.iter().filter(|p|p["packet"]["run_status"]=="running").count(),
            "committed_packets":packets.iter().filter(|p|p["packet"]["run_status"]=="committed").count(),
            "stream_matches_canonical":true,"stream_closed_after_delete":true,
            "packets_sha256":format!("{:x}",Sha256::digest(&packet_bytes)),"canonical_frames_sha256":format!("{:x}",Sha256::digest(&canonical_bytes)),
            "receipt":receipt,"case":public,"outbox_empty":std::fs::read_dir(directory.join("outbox"))?.next().is_none()
        }))?
    );
    Ok(())
}
