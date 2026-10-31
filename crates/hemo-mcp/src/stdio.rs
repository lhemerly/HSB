//! Newline-delimited UTF-8 JSON with bounded frames, request admission and writes.
//! No application data or diagnostics are written to stdout outside JSON-RPC.
use crate::{
    catalog,
    protocol::{self, Action, Protocol},
    service::{Cancellation, Service, ToolError},
};
use serde_json::Value;
use std::{future::Future, io, sync::Arc, time::Duration};
use tokio::{
    io::{AsyncBufRead, AsyncBufReadExt, AsyncRead, AsyncWrite, AsyncWriteExt, BufReader},
    sync::{OwnedSemaphorePermit, Semaphore},
    task::JoinSet,
};
use zeroize::Zeroizing;
#[derive(Clone, Copy)]
pub struct Options {
    /// Includes base64 and JSON overhead, not just decoded geometry.
    pub maximum_message_bytes: usize,
    pub maximum_response_bytes: usize,
    pub compute_parallelism: usize,
    pub control_parallelism: usize,
    pub maximum_requests: usize,
    pub write_timeout: Duration,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            maximum_message_bytes: 500_000_000,
            maximum_response_bytes: 64_000_000,
            compute_parallelism: 2,
            control_parallelism: 2,
            maximum_requests: 65536,
            write_timeout: Duration::from_secs(10),
        }
    }
}
impl Options {
    fn validate(self) -> io::Result<()> {
        if !(1024..=500_000_000).contains(&self.maximum_message_bytes)
            || !(4096..=64_000_000).contains(&self.maximum_response_bytes)
            || !(1..=8).contains(&self.compute_parallelism)
            || !(1..=8).contains(&self.control_parallelism)
            || !(1..=65536).contains(&self.maximum_requests)
            || self.write_timeout.is_zero()
            || self.write_timeout > Duration::from_secs(60)
        {
            return Err(io::Error::other("invalid MCP transport limits"));
        }
        Ok(())
    }
}
async fn read_frame<R: AsyncBufRead + Unpin>(
    reader: &mut R,
    buffer: &mut Zeroizing<Vec<u8>>,
    limit: usize,
) -> io::Result<Option<Zeroizing<Vec<u8>>>> {
    loop {
        let chunk = reader.fill_buf().await?;
        if chunk.is_empty() {
            return if buffer.is_empty() {
                Ok(None)
            } else {
                Err(io::Error::other("unterminated JSON-RPC frame"))
            };
        }
        let newline = chunk.iter().position(|c| *c == b'\n');
        let take = newline.map_or(chunk.len(), |n| n + 1);
        if buffer.len().saturating_add(take) > limit {
            return Err(io::Error::other("JSON-RPC frame exceeds byte limit"));
        }
        buffer.extend_from_slice(&chunk[..take]);
        reader.consume(take);
        if newline.is_some() {
            return Ok(Some(std::mem::replace(buffer, Zeroizing::new(Vec::new()))));
        }
    }
}
struct BoundedJson {
    bytes: Zeroizing<Vec<u8>>,
    limit: usize,
}
impl io::Write for BoundedJson {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if self.bytes.len().saturating_add(bytes.len()) > self.limit {
            return Err(io::Error::other("JSON-RPC response exceeds byte limit"));
        }
        self.bytes.extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
async fn write<W: AsyncWrite + Unpin>(
    writer: &mut W,
    value: Value,
    options: Options,
) -> io::Result<()> {
    let mut buffer = BoundedJson {
        bytes: Zeroizing::new(Vec::new()),
        limit: options.maximum_response_bytes - 1,
    };
    if serde_json::to_writer(&mut buffer, &value).is_err() {
        buffer.bytes.clear();
        let failure = protocol::error(
            value.get("id").cloned().unwrap_or(Value::Null),
            -32603,
            "response exceeds configured limit; operation may have taken effect; reconcile session status",
        );
        serde_json::to_writer(&mut buffer, &failure).map_err(io::Error::other)?;
    }
    buffer.bytes.push(b'\n');
    tokio::time::timeout(options.write_timeout, async {
        writer.write_all(&buffer.bytes).await?;
        writer.flush().await
    })
    .await
    .map_err(|_| io::Error::other("MCP write deadline exceeded"))?
}
struct Done {
    id: Value,
    result: Value,
    cancellation: Option<Arc<Cancellation>>,
    _permit: OwnedSemaphorePermit,
}
/// Serve a single trusted-owner connection. EOF, shutdown, framing/write failure
/// cancels simulation reservations and drains admitted workers before returning.
/// The host then finalizes sessions; forced process death remains a crash window.
pub async fn serve<R, W, F>(
    reader: R,
    mut writer: W,
    service: Arc<Service>,
    options: Options,
    shutdown: F,
) -> io::Result<()>
where
    R: AsyncRead + Unpin,
    W: AsyncWrite + Unpin,
    F: Future<Output = ()>,
{
    options.validate()?;
    let mut reader = BufReader::new(reader);
    let mut buffer = Zeroizing::new(Vec::new());
    let mut protocol = Protocol::new(options.maximum_requests);
    let compute = Arc::new(Semaphore::new(options.compute_parallelism));
    let control = Arc::new(Semaphore::new(options.control_parallelism));
    let mut jobs = JoinSet::<Done>::new();
    tokio::pin!(shutdown);
    let outcome = loop {
        tokio::select! {
            _=&mut shutdown=>break Ok(()),
            done=jobs.join_next(),if !jobs.is_empty()=>{
                match done {
                    Some(Ok(done))=>{
                        protocol.completed(&done.id);
                        if done.cancellation.as_ref().is_none_or(|c|!c.is_cancelled())
                            && let Err(error)=write(&mut writer,done.result,options).await {break Err(error);}
                        // Permit remains alive until the response is consumed or dropped.
                    }
                    _=>break Err(io::Error::other("MCP task failed")),
                }
            }
            frame=read_frame(&mut reader,&mut buffer,options.maximum_message_bytes)=>{
                let frame=match frame {Ok(Some(frame))=>frame,Ok(None)=>break Ok(()),Err(e)=>break Err(e)};
                let message=match serde_json::from_slice(&frame) {
                    Ok(value)=>value,
                    Err(_)=>{if let Err(e)=write(&mut writer,protocol::error(Value::Null,-32700,"invalid JSON"),options).await {break Err(e);}continue;}
                };
                drop(frame);
                match protocol.accept(message) {
                    Action::None=>{},
                    Action::Reply(value)=>if let Err(e)=write(&mut writer,value,options).await {break Err(e);},
                    Action::Call{id,name,arguments,cancellation}=>{
                        let pool=if matches!(name.as_str(),"query_clinical_metrics"|"destroy_twin"|"get_repair_comparison_status"|"cancel_repair_comparison"|"get_repair_comparison_result"|"release_repair_comparison_result"|"get_repair_comparison_frame"|"get_sensitivity_study_status"|"cancel_sensitivity_study"|"get_sensitivity_study_result"|"get_sensitivity_study_scenario"|"get_sensitivity_study_configuration"|"get_sensitivity_study_frame"|"release_sensitivity_study_result") {&control} else {&compute};
                        let permit=match pool.clone().try_acquire_owned() {Ok(p)=>p,Err(_)=>{
                            protocol.completed(&id);
                            if let Err(e)=write(&mut writer,protocol::reply(id,catalog::tool_result(Err(ToolError::capacity()))),options).await {break Err(e);}continue;
                        }};
                        let service=service.clone();
                        jobs.spawn_blocking(move || {
                            let result=std::panic::catch_unwind(std::panic::AssertUnwindSafe(||service.execute(&name,arguments,&cancellation))).unwrap_or(Err(ToolError{code:"internal",message:"operation failed"}));
                            Done{id:id.clone(),result:protocol::reply(id,catalog::tool_result(result)),cancellation:Some(cancellation),_permit:permit}
                        });
                    }
                    Action::Resource{id,uri}=>{
                        let permit=match control.clone().try_acquire_owned() {Ok(p)=>p,Err(_)=>{
                            if let Err(e)=write(&mut writer,protocol::error(id,-32000,"control capacity reached"),options).await {break Err(e);}continue;
                        }};
                        let service=service.clone();
                        jobs.spawn_blocking(move || {
                            let result=match std::panic::catch_unwind(std::panic::AssertUnwindSafe(||protocol::read_resource(&service,&uri))) {
                                Ok(Ok(result))=>protocol::reply(id.clone(),result),
                                Ok(Err(_))=>protocol::error(id.clone(),-32002,"resource unavailable"),
                                Err(_)=>protocol::error(id.clone(),-32603,"operation failed"),
                            };
                            Done{id,result,cancellation:None,_permit:permit}
                        });
                    }
                }
            }
        }
    };
    protocol.cancel_all();
    while jobs.join_next().await.is_some() {}
    outcome
}
