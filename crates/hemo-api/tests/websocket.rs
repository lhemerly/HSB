#[allow(dead_code)]
#[path = "../../hemo-lifecycle/tests/common/mod.rs"]
mod common;
use axum::serve::ListenerExt;
use axum::{
    body::{Body, to_bytes},
    http::{Request, StatusCode},
};
use futures_util::{SinkExt, StreamExt};
use hemo_api::{Api, ApiOptions, auth::StaticTokens, stream::StreamOptions};
use hemo_dataset::{
    Checkpoint, CheckpointReceipt, CheckpointStore, DatasetRepository, FileCheckpoints,
    FileDataset, FileOutbox, StoreError,
};
use hemo_lifecycle::OwnerId;
use serde_json::{Value, json};
use std::{
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::Duration,
};
use tokio_tungstenite::{
    MaybeTlsStream, WebSocketStream,
    tungstenite::{Message, client::IntoClientRequest},
};
use tower::ServiceExt;
use uuid::Uuid;

const TOKEN: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
const FOREIGN: &str = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";
type Socket = WebSocketStream<MaybeTlsStream<tokio::net::TcpStream>>;
struct FaultCheckpoints {
    inner: FileCheckpoints,
    fail: AtomicBool,
}
impl CheckpointStore for FaultCheckpoints {
    fn claim_registry(&self) -> Result<hemo_dataset::CheckpointLease, StoreError> {
        self.inner.claim_registry()
    }
    fn save(
        &self,
        c: &Checkpoint,
        p: Option<&CheckpointReceipt>,
    ) -> Result<CheckpointReceipt, StoreError> {
        if self.fail.load(Ordering::SeqCst) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        self.inner.save(c, p)
    }
    fn load(&self, id: Uuid) -> Result<Checkpoint, StoreError> {
        self.inner.load(id)
    }
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        self.inner.list(after, limit)
    }
    fn complete(&self, id: Uuid) -> Result<(), StoreError> {
        self.inner.complete(id)
    }
}
struct Server {
    _directory: tempfile::TempDir,
    api: Api,
    repository: Arc<FileDataset>,
    checkpoints: Arc<FaultCheckpoints>,
    clock: Arc<common::ManualClock>,
    id: Uuid,
    owner: OwnerId,
    address: std::net::SocketAddr,
    server: tokio::task::JoinHandle<std::io::Result<()>>,
}
impl Drop for Server {
    fn drop(&mut self) {
        self.server.abort();
    }
}
impl Server {
    async fn new(stream: StreamOptions) -> Self {
        Self::with_small_send_buffer(stream, false).await
    }
    async fn with_small_send_buffer(stream: StreamOptions, small: bool) -> Self {
        let directory = tempfile::tempdir().unwrap();
        let repository = Arc::new(FileDataset::open(directory.path().join("dataset")).unwrap());
        let owner = OwnerId::default();
        let clock = Arc::new(common::ManualClock::default());
        let auth = StaticTokens::new(vec![
            (TOKEN.to_owned().into(), owner),
            (FOREIGN.to_owned().into(), OwnerId::default()),
        ])
        .unwrap();
        let checkpoints = Arc::new(FaultCheckpoints {
            inner: FileCheckpoints::open(directory.path().join("checkpoints")).unwrap(),
            fail: AtomicBool::new(false),
        });
        let api = Api::new(
            repository.clone(),
            Arc::new(FileOutbox::open(directory.path().join("outbox")).unwrap()),
            checkpoints.clone(),
            Arc::new(auth),
            clock.clone(),
            ApiOptions {
                stream,
                ..Default::default()
            },
        )
        .unwrap();
        let id = api
            .registry()
            .insert(owner, common::twin(), common::context())
            .unwrap();
        let listener = tokio::net::TcpListener::bind("127.0.0.1:0").await.unwrap();
        let address = listener.local_addr().unwrap();
        let listener = listener.tap_io(move |tcp| {
            if small {
                socket2::SockRef::from(&*tcp)
                    .set_send_buffer_size(1024)
                    .unwrap();
            }
        });
        let router = api.router();
        let server = tokio::spawn(async move { axum::serve(listener, router).await });
        Self {
            _directory: directory,
            api,
            repository,
            checkpoints,
            clock,
            id,
            owner,
            address,
            server,
        }
    }
    fn request(&self, token: Option<&str>) -> Request<()> {
        let mut request = format!("ws://{}/v1/twins/{}/stream", self.address, self.id)
            .into_client_request()
            .unwrap();
        if let Some(token) = token {
            request
                .headers_mut()
                .insert("authorization", format!("Bearer {token}").parse().unwrap());
        }
        request.headers_mut().insert(
            "sec-websocket-protocol",
            "hemo.waveforms.v1".parse().unwrap(),
        );
        request
    }
    async fn connect(&self) -> Socket {
        let (mut socket, response) = tokio_tungstenite::connect_async(self.request(Some(TOKEN)))
            .await
            .unwrap();
        assert_eq!(response.status(), StatusCode::SWITCHING_PROTOCOLS);
        assert_eq!(
            response.headers()["x-hemo-data-policy"],
            "individual-cases-v1"
        );
        assert_eq!(
            response.headers()["sec-websocket-protocol"],
            "hemo.waveforms.v1"
        );
        let hello = event(&mut socket).await;
        assert_eq!(hello["type"], "hello");
        assert_eq!(hello["cadence_hz"], 60);
        assert_eq!(
            hello["policy"]["publication_unit"],
            "individual_deidentified_case"
        );
        socket
    }
    async fn call(&self, method: &str, suffix: &str, body: Option<Value>) -> Value {
        self.call_status(method, suffix, body, StatusCode::OK).await
    }
    async fn call_status(
        &self,
        method: &str,
        suffix: &str,
        body: Option<Value>,
        expected: StatusCode,
    ) -> Value {
        let request = Request::builder()
            .method(method)
            .uri(format!("/v1/twins/{}{suffix}", self.id))
            .header("authorization", format!("Bearer {TOKEN}"))
            .header("content-type", "application/json")
            .body(body.map_or_else(Body::empty, |b| Body::from(b.to_string())))
            .unwrap();
        let response = self.api.router().oneshot(request).await.unwrap();
        let status = response.status();
        let bytes = to_bytes(response.into_body(), 10_000_000).await.unwrap();
        assert_eq!(status, expected, "{}", String::from_utf8_lossy(&bytes));
        serde_json::from_slice(&bytes).unwrap()
    }
}

#[tokio::test]
async fn checkpoint_failure_after_live_commit_emits_terminal_failure_and_preserves_result() {
    let server = Server::new(Default::default()).await;
    let mut socket = server.connect().await;
    server.checkpoints.fail.store(true, Ordering::SeqCst);
    let request =
        json!({"solver":"wave1d","duration_seconds":0.01,"sample_interval_seconds":0.002});
    let failure = server
        .call_status(
            "POST",
            "/simulate",
            Some(request.clone()),
            StatusCode::SERVICE_UNAVAILABLE,
        )
        .await;
    assert_eq!(failure["error"]["code"], "retention_pending");
    let packet = tokio::time::timeout(Duration::from_secs(3), async {
        loop {
            let packet = event(&mut socket).await;
            if packet["type"] == "waveforms" && packet["complete"] == true {
                break packet;
            }
        }
    })
    .await
    .expect("missing terminal checkpoint failure");
    assert_eq!(packet["run_status"], "failed");
    assert_eq!(packet["error_code"], "retention_pending");
    assert!(packet["frames"].as_array().unwrap().is_empty());
    assert!(packet["committed_generation"].is_null());
    let pending = server.call("GET", "", None).await;
    assert_eq!(pending["checkpoint"]["pending"], true);
    assert_eq!(pending["checkpoint"]["last_durable"]["sequence"], 0);
    assert_eq!(
        pending["twin"]["latest_run_id"],
        packet["identity"]["run_id"]
    );
    let result = server.call("GET", "/result", None).await;
    assert!(!result["frames"].as_array().unwrap().is_empty());
    server.checkpoints.fail.store(false, Ordering::SeqCst);
    server
        .api
        .registry()
        .retry_checkpoint(server.id, server.owner)
        .unwrap();
    let repaired = server.call("GET", "", None).await;
    assert_eq!(repaired["checkpoint"]["pending"], false);
    assert_eq!(repaired["checkpoint"]["last_durable"]["sequence"], 1);
    assert_eq!(
        repaired["twin"]["latest_run_id"],
        pending["twin"]["latest_run_id"]
    );
    let next = server.call("POST", "/simulate", Some(request)).await;
    assert_ne!(next["run_id"], packet["identity"]["run_id"]);
    tokio::time::timeout(Duration::from_secs(3), async {
        loop {
            let packet = event(&mut socket).await;
            if packet["type"] == "waveforms" && packet["complete"] == true {
                assert_eq!(packet["run_status"], "committed");
                assert_eq!(packet["identity"]["run_id"], next["run_id"]);
                break;
            }
        }
    })
    .await
    .expect("missing replacement committed run");
    socket.close(None).await.unwrap();
    server.api.shutdown().await.unwrap();
}

#[tokio::test]
async fn a_nonreading_socket_hits_the_send_deadline_and_releases_its_slot() {
    let server = Server::with_small_send_buffer(
        StreamOptions {
            maximum_connections: 1,
            send_timeout: Duration::from_millis(100),
            ..Default::default()
        },
        true,
    )
    .await;
    let tcp = tokio::net::TcpSocket::new_v4().unwrap();
    tcp.set_recv_buffer_size(1024).unwrap();
    let tcp = tcp.connect(server.address).await.unwrap();
    let (mut slow, _) =
        tokio_tungstenite::client_async(server.request(Some(TOKEN)), MaybeTlsStream::Plain(tcp))
            .await
            .unwrap();
    assert_eq!(event(&mut slow).await["type"], "hello");
    // Leave this socket unread while an actual solver produces sample packets.
    let simulation = server.call(
        "POST",
        "/simulate",
        Some(json!({"solver":"wave1d","duration_seconds":0.5,"sample_interval_seconds":0.0001})),
    );
    let replacement = async {
        tokio::time::timeout(Duration::from_secs(8), async {
            loop {
                tokio::time::sleep(Duration::from_millis(50)).await;
                match tokio_tungstenite::connect_async(server.request(Some(TOKEN))).await {
                    Ok((mut socket, _)) => {
                        assert_eq!(event(&mut socket).await["type"], "hello");
                        socket.close(None).await.unwrap();
                        break;
                    }
                    Err(tokio_tungstenite::tungstenite::Error::Http(response)) => {
                        assert_eq!(response.status(), StatusCode::SERVICE_UNAVAILABLE)
                    }
                    other => panic!("unexpected handshake outcome: {other:?}"),
                }
            }
        })
        .await
        .expect("the stalled connection should release its slot after a bounded send")
    };
    let (run, ()) = tokio::join!(simulation, replacement);
    assert_eq!(run["frame_count"], 5001);
    drop(slow);
    server.api.shutdown().await.unwrap();
}
async fn event(socket: &mut Socket) -> Value {
    tokio::time::timeout(Duration::from_secs(5), async {
        loop {
            match socket.next().await.unwrap().unwrap() {
                Message::Text(t) => return serde_json::from_str(&t).unwrap(),
                Message::Ping(p) => socket.send(Message::Pong(p)).await.unwrap(),
                other => panic!("expected JSON event, got {other:?}"),
            }
        }
    })
    .await
    .unwrap()
}
async fn closed(socket: &mut Socket) -> u16 {
    tokio::time::timeout(Duration::from_secs(5), async {
        loop {
            match socket.next().await.unwrap().unwrap() {
                Message::Close(Some(frame)) => {
                    let _ = socket.flush().await;
                    return frame.code.into();
                }
                Message::Text(_) | Message::Pong(_) => {}
                other => panic!("expected close, got {other:?}"),
            }
        }
    })
    .await
    .unwrap()
}
#[tokio::test]
async fn websocket_authentication_isolation_capacity_and_release() {
    let server = Server::new(StreamOptions {
        maximum_connections: 1,
        ..Default::default()
    })
    .await;
    for (token, status) in [
        (None, StatusCode::UNAUTHORIZED),
        (Some(FOREIGN), StatusCode::NOT_FOUND),
    ] {
        match tokio_tungstenite::connect_async(server.request(token)).await {
            Err(tokio_tungstenite::tungstenite::Error::Http(response)) => {
                assert_eq!(response.status(), status)
            }
            _ => panic!("handshake should be rejected"),
        }
    }
    let mut socket = server.connect().await;
    match tokio_tungstenite::connect_async(server.request(Some(TOKEN))).await {
        Err(tokio_tungstenite::tungstenite::Error::Http(response)) => {
            assert_eq!(response.status(), StatusCode::SERVICE_UNAVAILABLE)
        }
        _ => panic!("connection capacity should be held after upgrade"),
    }
    socket
        .send(Message::Text("not a REST command".into()))
        .await
        .unwrap();
    assert_eq!(closed(&mut socket).await, 1008);
    drop(socket);
    // Read the close frame only after the server has sent it; allow the task to
    // release its connection lease before admitting the replacement.
    tokio::time::sleep(Duration::from_millis(30)).await;
    let mut replacement = server.connect().await;
    let (shutdown, code) = tokio::join!(server.api.shutdown(), closed(&mut replacement));
    shutdown.unwrap();
    assert_eq!(code, 1001);
}
#[tokio::test]
async fn real_websocket_frames_match_the_committed_http_result_and_report_gaps() {
    let server = Server::new(StreamOptions {
        buffered_frames: 8,
        frames_per_packet: 2,
        ..Default::default()
    })
    .await;
    let mut socket = server.connect().await;
    let simulation = server.call(
        "POST",
        "/simulate",
        Some(json!({"solver":"wave1d","duration_seconds":0.025,"sample_interval_seconds":0.00025})),
    );
    let receive = async {
        let mut packets = Vec::new();
        loop {
            let packet = event(&mut socket).await;
            if packet["type"] == "waveforms" {
                assert!(packet["frames"].as_array().unwrap().len() <= 2);
                let complete = packet["complete"] == true;
                packets.push(packet);
                if complete {
                    break;
                }
            }
        }
        packets
    };
    let (run, packets) = tokio::join!(simulation, receive);
    let canonical = server.call("GET", "/result?limit=256", None).await;
    assert_eq!(run["frame_count"], 101);
    let mut next = 0usize;
    let mut packet_sequence = 0u64;
    for packet in &packets {
        assert_eq!(packet["identity"]["run_id"], run["run_id"]);
        assert_eq!(packet["identity"]["run_sequence"], run["run_sequence"]);
        assert_eq!(packet["identity"]["revision_id"], run["revision_id"]);
        packet_sequence += 1;
        assert_eq!(packet["packet_sequence"], packet_sequence);
        let frames = packet["frames"].as_array().unwrap();
        let gap = frames
            .first()
            .map_or(0, |f| f["frame_index"].as_u64().unwrap() as usize - next);
        assert_eq!(packet["skipped_source_frames"], gap);
        for frame in frames {
            let index = frame["frame_index"].as_u64().unwrap() as usize;
            assert!(index >= next);
            next = index + 1;
            assert_eq!(frame["sample"], canonical["frames"][index]);
        }
    }
    assert_eq!(next, 101);
    let last = packets.last().unwrap();
    assert_eq!(last["run_status"], "committed");
    assert_eq!(last["committed_generation"], run["generation"]);
    server.call("DELETE", "", None).await;
    let ending = event(&mut socket).await;
    assert_eq!(ending["type"], "session_closed");
    assert_eq!(closed(&mut socket).await, 1001);
}
#[tokio::test]
async fn stream_is_read_only_and_does_not_keep_a_session_alive() {
    let server = Server::new(Default::default()).await;
    let mut socket = server.connect().await;
    socket
        .send(Message::Ping(vec![1, 2, 3].into()))
        .await
        .unwrap();
    server.clock.set_ms(900_000);
    let reason = tokio::time::timeout(Duration::from_secs(3), async {
        loop {
            match socket.next().await.unwrap().unwrap() {
                Message::Pong(bytes) => assert_eq!(&bytes[..], &[1, 2, 3]),
                Message::Text(text) => {
                    let event: Value = serde_json::from_str(&text).unwrap();
                    if event["type"] == "session_closed" {
                        break event;
                    }
                }
                other => panic!("unexpected event {other:?}"),
            }
        }
    })
    .await
    .unwrap();
    assert_eq!(reason["reason"], "expired");
    assert_eq!(closed(&mut socket).await, 1001);
    assert!(server.repository.list(None, 100).unwrap().is_empty());
    server.api.registry().sweep().unwrap();
    assert_eq!(server.repository.list(None, 100).unwrap().len(), 1);
}
#[tokio::test]
async fn revision_changes_invalidate_previous_samples_and_cancel_is_visible() {
    let server = Server::new(Default::default()).await;
    let old = server
        .call(
            "POST",
            "/simulate",
            Some(
                json!({"solver":"wave1d","duration_seconds":0.01,"sample_interval_seconds":0.002}),
            ),
        )
        .await;
    let mut socket = server.connect().await;
    loop {
        let packet = event(&mut socket).await;
        if packet["type"] == "waveforms" {
            assert_eq!(packet["identity"]["run_id"], old["run_id"]);
            break;
        }
    }
    let revised=server.call("POST","/intervene",Some(json!({"interventions":[{"kind":"occlude","branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":2}}]}))).await;
    loop {
        let state = event(&mut socket).await;
        if state["type"] == "state" && state["revision_id"] == revised["revision_id"] {
            assert_eq!(state["discard_provisional"], true);
            break;
        }
    }
    let job = server
        .api
        .registry()
        .prepare_simulation(server.id, server.owner)
        .unwrap();
    loop {
        let state = event(&mut socket).await;
        if state["type"] == "state"
            && state["in_flight_run_id"] == job.identity().run_id.to_string()
        {
            break;
        }
    }
    server.call("DELETE", "/simulation", None).await;
    assert!(job.is_cancelled());
    loop {
        let state = event(&mut socket).await;
        if state["type"] == "state" && state["in_flight_run_id"].is_null() {
            assert_eq!(state["discard_provisional"], true);
            break;
        }
    }
    let (shutdown, code) = tokio::join!(server.api.shutdown(), closed(&mut socket));
    shutdown.unwrap();
    assert_eq!(code, 1001);
}

#[tokio::test]
async fn browser_tickets_are_single_use_session_scoped_and_do_not_authorize_mutations() {
    let server = Server::new(Default::default()).await;
    let foreign = Request::builder()
        .method("POST")
        .uri(format!("/v1/twins/{}/stream-ticket", server.id))
        .header("authorization", format!("Bearer {FOREIGN}"))
        .body(Body::empty())
        .unwrap();
    assert_eq!(
        server.api.router().oneshot(foreign).await.unwrap().status(),
        StatusCode::NOT_FOUND
    );
    let ticket = server.call("POST", "/stream-ticket", None).await;
    assert_eq!(ticket["single_use"], true);
    assert_eq!(ticket["expires_in_seconds"], 30.0);
    let protocols = ticket["protocols"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect::<Vec<_>>()
        .join(", ");
    let mut request = server.request(None);
    request
        .headers_mut()
        .insert("sec-websocket-protocol", protocols.parse().unwrap());
    let mut wrong = request.clone();
    *wrong.uri_mut() = format!("ws://{}/v1/twins/{}/stream", server.address, Uuid::new_v4())
        .parse()
        .unwrap();
    match tokio_tungstenite::connect_async(wrong).await {
        Err(tokio_tungstenite::tungstenite::Error::Http(response)) => {
            assert_eq!(response.status(), StatusCode::UNAUTHORIZED)
        }
        _ => panic!("ticket escaped session scope"),
    }
    let mutation = Request::builder()
        .method("DELETE")
        .uri(format!("/v1/twins/{}", server.id))
        .header("sec-websocket-protocol", &protocols)
        .body(Body::empty())
        .unwrap();
    assert_eq!(
        server
            .api
            .router()
            .oneshot(mutation)
            .await
            .unwrap()
            .status(),
        StatusCode::UNAUTHORIZED
    );
    let (mut socket, response) = tokio_tungstenite::connect_async(request.clone())
        .await
        .unwrap();
    assert_eq!(
        response.headers()["sec-websocket-protocol"],
        "hemo.waveforms.v1"
    );
    assert_eq!(event(&mut socket).await["type"], "hello");
    match tokio_tungstenite::connect_async(request).await {
        Err(tokio_tungstenite::tungstenite::Error::Http(response)) => {
            assert_eq!(response.status(), StatusCode::UNAUTHORIZED)
        }
        _ => panic!("ticket replay was accepted"),
    }
    let (shutdown, code) = tokio::join!(server.api.shutdown(), closed(&mut socket));
    shutdown.unwrap();
    assert_eq!(code, 1001);
}

#[tokio::test]
async fn ticket_capacity_is_bounded_and_exact_expiry_releases_admission() {
    let server = Server::new(StreamOptions {
        maximum_connections: 1,
        ..Default::default()
    })
    .await;
    let first = server.call("POST", "/stream-ticket", None).await;
    for _ in 0..3 {
        server.call("POST", "/stream-ticket", None).await;
    }
    let mint = Request::builder()
        .method("POST")
        .uri(format!("/v1/twins/{}/stream-ticket", server.id))
        .header("authorization", format!("Bearer {TOKEN}"))
        .body(Body::empty())
        .unwrap();
    assert_eq!(
        server.api.router().oneshot(mint).await.unwrap().status(),
        StatusCode::SERVICE_UNAVAILABLE
    );
    server.clock.set_ms(30_000);
    let mut request = server.request(None);
    request.headers_mut().insert(
        "sec-websocket-protocol",
        format!(
            "hemo.waveforms.v1, {}",
            first["protocols"][1].as_str().unwrap()
        )
        .parse()
        .unwrap(),
    );
    match tokio_tungstenite::connect_async(request).await {
        Err(tokio_tungstenite::tungstenite::Error::Http(response)) => {
            assert_eq!(response.status(), StatusCode::UNAUTHORIZED)
        }
        _ => panic!("expired ticket was accepted"),
    }
    let fresh = server.call("POST", "/stream-ticket", None).await;
    assert_ne!(fresh["protocols"][1], first["protocols"][1]);
    server.api.shutdown().await.unwrap();
}
