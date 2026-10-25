//! Authenticated live waveform transport. Samples come from numerical workers;
//! the 60 Hz transport cadence is distinct from simulation-relative time.
mod buffer;
mod tickets;
use crate::{
    Api, blocking,
    error::{ApiError, Result},
};
use axum::{
    Json,
    extract::{
        Extension, Path, Query, Request, State,
        ws::{CloseFrame, Message, WebSocket, WebSocketUpgrade},
    },
    http::{HeaderMap, Method},
    response::{IntoResponse, Response},
};
use buffer::{Cursor, Subscription};
pub(crate) use buffer::{Hub, RunLease};
use futures_util::SinkExt;
use hemo_dataset::policy;
use hemo_lifecycle::{OwnerId, SessionError};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{sync::atomic::Ordering, time::Duration};
pub(crate) use tickets::Tickets;
use tokio::{
    sync::OwnedSemaphorePermit,
    time::{Instant, MissedTickBehavior},
};
use uuid::Uuid;

const CADENCE: Duration = Duration::from_nanos(1_000_000_000 / 60);
const MAX_PACKET_BYTES: usize = 1_048_576;
fn transport_interval() -> tokio::time::Interval {
    let mut interval = tokio::time::interval(CADENCE);
    interval.set_missed_tick_behavior(MissedTickBehavior::Skip);
    interval
}
#[derive(Clone, Copy)]
pub struct StreamOptions {
    pub maximum_connections: usize,
    /// Shared history per subscribed twin; not a per-client queue.
    pub buffered_frames: usize,
    pub frames_per_packet: usize,
    pub send_timeout: Duration,
    pub observation_timeout: Duration,
}
impl Default for StreamOptions {
    fn default() -> Self {
        Self {
            maximum_connections: 32,
            buffered_frames: 128,
            frames_per_packet: 8,
            send_timeout: Duration::from_secs(2),
            observation_timeout: Duration::from_secs(5),
        }
    }
}
impl StreamOptions {
    pub(crate) fn validate(self) -> hemo_core::Result<()> {
        if !(1..=256).contains(&self.maximum_connections)
            || !(1..=1024).contains(&self.buffered_frames)
            || self
                .maximum_connections
                .saturating_mul(self.buffered_frames)
                > 32768
            || !(1..=16).contains(&self.frames_per_packet)
            || self.send_timeout.is_zero()
            || self.send_timeout > Duration::from_secs(30)
            || self.observation_timeout.is_zero()
            || self.observation_timeout > Duration::from_secs(30)
        {
            return Err(hemo_core::Error::InvalidInput(
                "invalid waveform stream limits",
            ));
        }
        Ok(())
    }
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct NoQuery {}
pub(crate) fn ticket_owner(api: &Api, request: &Request) -> Option<OwnerId> {
    if request.method() != Method::GET {
        return None;
    }
    let id = Uuid::parse_str(
        request
            .uri()
            .path()
            .strip_prefix("/v1/twins/")?
            .strip_suffix("/stream")?,
    )
    .ok()?;
    let protocol = ticket_protocol(request.headers())?;
    api.0.tickets.consume(protocol, id, api.0.clock.now())
}
fn ticket_protocol(headers: &HeaderMap) -> Option<&str> {
    let mut ticket = None;
    let mut version = false;
    let mut count = 0usize;
    for header in headers.get_all("sec-websocket-protocol") {
        for value in header.to_str().ok()?.split(',').map(str::trim) {
            count += 1;
            if count > 4 {
                return None;
            }
            if value == "hemo.waveforms.v1" {
                version = true;
            }
            if value.starts_with(tickets::PREFIX) {
                if ticket.is_some() {
                    return None;
                }
                ticket = Some(value);
            }
        }
    }
    if version { ticket } else { None }
}
pub(crate) async fn mint_ticket(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Json<Value>> {
    let id = Uuid::parse_str(&value).map_err(|_| ApiError::bad("invalid UUID"))?;
    // This capability-minting route accepts no application body or metadata.
    if tokio::time::timeout(
        api.0.options.upload_timeout,
        axum::body::to_bytes(request.into_body(), 0),
    )
    .await
    .map_err(|_| ApiError::bad("ticket request deadline exceeded"))?
    .is_err()
    {
        return Err(ApiError::bad("stream ticket request body must be empty"));
    }
    blocking(api.control_permit()?, move || {
        api.0.registry.read(id, owner, |_| ())?;
        let lifetime = Duration::from_secs(30).min(api.0.options.sessions.idle_ttl);
        let protocol = api.0.tickets.mint(owner, id, api.0.clock.now(), lifetime)?;
        Ok(Json(json!(crate::outputs::StreamTicket {
            websocket_path: format!("/v1/twins/{id}/stream"),
            protocols: ["hemo.waveforms.v1".into(), protocol],
            expires_in_seconds: lifetime.as_secs_f64(),
            single_use: true
        })))
    })
    .await
}
pub(crate) async fn upgrade(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    query: std::result::Result<Query<NoQuery>, axum::extract::rejection::QueryRejection>,
    upgrade: std::result::Result<
        WebSocketUpgrade,
        axum::extract::ws::rejection::WebSocketUpgradeRejection,
    >,
) -> Result<Response> {
    query.map_err(|_| ApiError::bad("stream query parameters are not supported"))?;
    let id = Uuid::parse_str(&value).map_err(|_| ApiError::bad("invalid UUID"))?;
    let upgrade = upgrade.map_err(|_| ApiError::bad("WebSocket upgrade required"))?;
    if api.0.closing.load(Ordering::Acquire) {
        return Err(ApiError::busy());
    }
    let permit = api
        .0
        .streams
        .clone()
        .try_acquire_owned()
        .map_err(|_| ApiError::busy())?;
    // Subscribe first, then snapshot: a worker completing between these steps
    // cannot be lost. Older seeded results cannot replace newer reservations.
    let subscription = api
        .0
        .hub
        .subscribe(id, owner)
        .ok_or_else(ApiError::internal)?;
    let registry = api.0.registry.clone();
    let seed = blocking(api.control_permit()?, move || {
        Ok(registry.read(id, owner, |t| {
            t.latest_result().map(|r| buffer::seed_snapshot(r))
        })?)
    })
    .await?;
    if let Some((identity, generation, index, frame)) = seed {
        api.0.hub.seed(owner, identity, generation, index, frame);
    }
    Ok(upgrade
        .protocols(["hemo.waveforms.v1"])
        .max_message_size(4096)
        .max_frame_size(4096)
        .read_buffer_size(4096)
        .write_buffer_size(0)
        .max_write_buffer_size(MAX_PACKET_BYTES * 2)
        .on_upgrade(move |socket| serve(socket, api, owner, id, subscription, permit))
        .into_response())
}
async fn write(socket: &mut WebSocket, message: Message, timeout: Duration) -> bool {
    matches!(
        tokio::time::timeout(timeout, socket.send(message)).await,
        Ok(Ok(()))
    )
}
async fn send_json(socket: &mut WebSocket, value: Value, timeout: Duration) -> bool {
    let Ok(text) = serde_json::to_string(&value) else {
        return false;
    };
    text.len() <= MAX_PACKET_BYTES && write(socket, Message::Text(text.into()), timeout).await
}
async fn close(socket: &mut WebSocket, code: u16, reason: &'static str, timeout: Duration) {
    if !write(
        socket,
        Message::Close(Some(CloseFrame {
            code,
            reason: reason.into(),
        })),
        timeout,
    )
    .await
    {
        return;
    }
    // Drain the peer's bounded close handshake. Dropping a TCP socket with an
    // unread ping can reset it and erase the final close frame at the client.
    let _ = tokio::time::timeout(timeout, async {
        for _ in 0..64 {
            match socket.recv().await {
                Some(Ok(Message::Close(_))) => {
                    let _ = socket.flush().await;
                    break;
                }
                None | Some(Err(_)) => break,
                _ => {}
            }
        }
    })
    .await;
}
async fn serve(
    mut socket: WebSocket,
    api: Api,
    owner: OwnerId,
    id: Uuid,
    subscription: Subscription,
    _permit: OwnedSemaphorePermit,
) {
    let options = api.0.options.stream;
    let started = Instant::now();
    let mut interval = transport_interval();
    let mut cursor = Cursor::default();
    let mut last_state = None;
    let mut last_observed = started;
    let mut last_sent = started;
    let mut incoming_window = started;
    let mut incoming_count = 0usize;
    let mut packet_sequence = 0u64;
    if !send_json(&mut socket, json!({"type":"hello","protocol":"hemo.waveforms.v1","twin_id":id,"solver":"wave1d","cadence_hz":60,"buffered_frames":options.buffered_frames,"frames_per_packet":options.frames_per_packet,"policy":policy::current_policy(),"semantics":"provisional worker samples; only a committed run is canonical"}), options.send_timeout).await { return; }
    loop {
        tokio::select! {
            incoming = socket.recv() => {
                let Some(Ok(message)) = incoming else { break; };
                if incoming_window.elapsed() >= Duration::from_secs(1) { incoming_window = Instant::now(); incoming_count = 0; }
                incoming_count += 1;
                if incoming_count > 64 { close(&mut socket, 1008, "inbound message rate exceeded", options.send_timeout).await; break; }
                match message {
                    Message::Ping(_) => { if !matches!(tokio::time::timeout(options.send_timeout, socket.flush()).await, Ok(Ok(()))) {break;} }
                    Message::Pong(_) => {}
                    Message::Close(_) => { let _=tokio::time::timeout(options.send_timeout, socket.flush()).await; break; },
                    Message::Text(_) | Message::Binary(_) => { close(&mut socket, 1008, "use authenticated REST for commands", options.send_timeout).await; break; }
                }
            }
            _ = interval.tick() => {
                if api.0.closing.load(Ordering::Acquire) { close(&mut socket, 1001, "server shutdown", options.send_timeout).await; break; }
                let observation = match api.0.registry.observe(id, owner) {
                    Ok(Some(o)) => { last_observed = Instant::now(); o }
                    Ok(None) => {
                        if last_observed.elapsed() >= options.observation_timeout { close(&mut socket, 1013, "session observation unavailable", options.send_timeout).await; break; }
                        continue;
                    }
                    Err(error) => {
                        let reason = match error { SessionError::Expired => "expired", SessionError::Closed => "closed", SessionError::NotFound => "not_found", _ => "observation_failed" };
                        if send_json(&mut socket, json!({"type":"session_closed","reason":reason,"publication_status":"inspect_authenticated_session_status"}), options.send_timeout).await { close(&mut socket, 1001, "session unavailable", options.send_timeout).await; }
                        break;
                    }
                };
                let state = (observation.revision.as_uuid(), observation.generation, observation.in_flight.map(|i|i.run_id), observation.latest_run_id);
                if last_state != Some(state) {
                    let discard = last_state.is_some_and(|prior: (Uuid,u64,Option<Uuid>,Option<Uuid>)| prior.0 != state.0 || (prior.2.is_some() && prior.2 != state.2 && prior.2 != state.3) || (prior.1 != state.1 && state.3.is_none()));
                    if discard { cursor.reset(); }
                    if !send_json(&mut socket, json!({"type":"state","revision_id":state.0,"generation":state.1,"in_flight_run_id":state.2,"latest_committed_run_id":state.3,"discard_provisional":discard}), options.send_timeout).await { break; }
                    last_state = Some(state); last_sent = Instant::now();
                }
                if let Some(batch) = subscription.batch(observation, &mut cursor, options.frames_per_packet) {
                    packet_sequence += 1;
                    let frames = batch.frames.iter().map(|sample| json!({"frame_index":sample.index,"sample":crate::transport::frame_json(&sample.frame)})).collect::<Vec<_>>();
                    if !send_json(&mut socket, json!({"type":"waveforms","packet_sequence":packet_sequence,"connection_elapsed_seconds":started.elapsed().as_secs_f64(),"identity":batch.identity,"run_status":batch.phase,"committed_generation":batch.committed_generation,"error_code":batch.error_code,"frames":frames,"skipped_source_frames":batch.skipped,"caught_up":batch.caught_up,"complete":batch.caught_up && batch.phase != buffer::Phase::Running}), options.send_timeout).await { break; }
                    last_sent = Instant::now();
                } else if last_sent.elapsed() >= Duration::from_secs(1) {
                    if !send_json(&mut socket, json!({"type":"heartbeat","connection_elapsed_seconds":started.elapsed().as_secs_f64(),"expires_in_seconds":observation.expires_at.saturating_sub(api.0.clock.now()).as_secs_f64()}), options.send_timeout).await { break; }
                    last_sent = Instant::now();
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[tokio::test(start_paused = true)]
    async fn transport_cadence_is_sixty_hz_without_catch_up_bursts() {
        let start = Instant::now();
        let mut ticks = transport_interval();
        let mut scheduled = start;
        for _ in 0..=60 {
            scheduled = ticks.tick().await;
        }
        assert_eq!(scheduled.duration_since(start), CADENCE * 60);
        assert!(start.elapsed() >= CADENCE * 60);
        assert!(start.elapsed() <= CADENCE * 60 + Duration::from_millis(1));
        tokio::time::advance(Duration::from_secs(2)).await;
        ticks.tick().await;
        assert!(
            tokio::time::timeout(Duration::from_millis(1), ticks.tick())
                .await
                .is_err()
        );
    }
}
