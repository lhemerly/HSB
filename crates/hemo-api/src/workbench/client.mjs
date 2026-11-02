// Same-origin protocol client shared by the browser and the router integration
// check. Credentials never enter public state, URLs, storage or viewer frames.
export class WorkflowError extends Error {
  constructor(message, {code = 'request_failed', status = 0, uncertain = false} = {}) {
    super(message); Object.assign(this, {code, status, uncertain});
  }
}
class StaleRequest extends Error { constructor() {super(); this.name = 'StaleRequest';} }
const working = new Set(['preview_processing', 'processing', 'preparing', 'running', 'cancel_requested']);
export const activeExam = exam => Boolean(exam && (working.has(exam.status) || working.has(exam.anatomy?.status) ||
  exam.solid_models?.some(m => working.has(m.status) || m.runs.some(r => working.has(r.status))) || exam.meshes?.some(m => working.has(m.status))));
export const id = value => {
  if (!/^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$/i.test(value ?? '')) throw new WorkflowError('Select a valid study or model.');
  return value;
};
export function artifactPath(exam, {anatomy, model, run, mesh} = {}, name) {
  if (mesh && (anatomy || model || run)) throw new WorkflowError('Select one exact artifact revision.');
  let base = `/v1/exams/${id(exam)}`;
  const names = mesh ? ['anatomy.json','review.json','surface.vtp','mesh.vtu','meshing.json','mesher.log','driver.log'] : anatomy ? ['source-labelmap.nrrd','mask.nrrd','surface.vtp','preview.html','anatomy.json'] : model ? run ?
    ['execution.json','case.json','source.vtu','solver.log','driver.log','index.html','displacement.json','native/1-procs/result_001.vtu','native/1-procs/result_002.vtu'] :
    ['anatomy.json','review.json','surface.vtp','mesh.vtu','setup.json','case.json','preparation.json','preparation.log'] : ['preview.html','volume.nrrd'];
  if (!names.includes(name)) throw new WorkflowError('This artifact is not supported.');
  if (mesh) base += `/meshes/${id(mesh)}`;
  if (anatomy) base += `/anatomy/${id(anatomy)}`;
  if (model) base += `/solid-models/${id(model)}`;
  if (run) { if (!model) throw new WorkflowError('Select a model.'); base += `/runs/${id(run)}`; }
  return `${base}/artifacts/${name}`;
}
async function limitedBytes(response, limit) {
  const length = response.headers.get('content-length');
  if (length && Number(length) > limit) throw new WorkflowError('This response exceeds the browser limit.', {code:'response_limit'});
  const reader = response.body?.getReader();
  if (!reader) return new Uint8Array();
  let size = 0; const chunks = [];
  try {
    while (true) { const {done,value} = await reader.read(); if (done) break; size += value.length;
      if (size > limit) throw new WorkflowError('This response exceeds the browser limit.', {code:'response_limit'});
      chunks.push(value);
    }
  } catch (e) { await reader.cancel().catch(() => {}); throw e; }
  const bytes = new Uint8Array(size); let offset = 0;
  for (const chunk of chunks) { bytes.set(chunk,offset); offset += chunk.length; } return bytes;
}

export class Workbench {
  #fetch; #change; #token = ''; #epoch = 0; #reads = 0; #requests = new Set(); #timer = null; #pollUntil = 0; #autoPoll;
  constructor({fetch = globalThis.fetch.bind(globalThis), onChange = () => {}, autoPoll = true} = {}) {
    this.#fetch = fetch; this.#change = onChange; this.#autoPoll = autoPoll;
    this.state = {connected:false, busy:false, message:'Connect to your research workspace.', error:null,
      studies:[], exam:null, modelId:null, runId:null, meshId:null, policy:null, capabilities:null, limits:null, scope:0, pollPaused:false};
  }
  #set(patch) { this.state = {...this.state, ...patch}; this.#change(this.state); }
  #clearScope() {
    this.#epoch++; this.#reads++; clearTimeout(this.#timer); this.#timer = null; this.#pollUntil = 0;
    for (const c of this.#requests) c.abort(); this.#requests.clear();
    this.#set({scope:this.#epoch, busy:false, exam:null, modelId:null, runId:null, meshId:null, error:null, pollPaused:false});
  }
  disconnect() { this.#token = ''; this.#clearScope(); this.#set({connected:false, studies:[], policy:null, capabilities:null, limits:null, message:'Disconnected. Server jobs continue until completed or cancelled.'}); }
  async #request(path, {method = 'GET', body, json, bytes = false, limit = 8_000_000, publicRequest = false, policy = false} = {}) {
    if (!/^\/v1\/[a-zA-Z0-9_./-]+$/.test(path) || path.includes('..')) throw new WorkflowError('Invalid workspace request.');
    const epoch = this.#epoch, controller = new AbortController(); this.#requests.add(controller);
    const timer = setTimeout(() => controller.abort(), 180_000); const mutation = method !== 'GET';
    try {
      const headers = new Headers({'Accept':bytes ? '*/*' : 'application/json'});
      if (!publicRequest) { if (!this.#token) throw new WorkflowError('Connect first.', {code:'unauthorized'}); headers.set('Authorization', `Bearer ${this.#token}`); }
      if (policy) headers.set('X-Hemo-Exam-Policy-Ack', this.state.policy.version);
      if (json !== undefined) { headers.set('Content-Type','application/json'); body = JSON.stringify(json); }
      const response = await this.#fetch(path, {method, headers, body, signal:controller.signal, cache:'no-store', credentials:'omit', redirect:'error', referrerPolicy:'no-referrer'});
      if (epoch !== this.#epoch) throw new StaleRequest();
      if (!response.ok) {
        const raw = await limitedBytes(response,65_536); let detail;
        try { detail = JSON.parse(new TextDecoder().decode(raw)); } catch { detail = {}; }
        const messages = {401:'The access token was rejected. Reconnect with a valid token.', 404:'This study or artifact is no longer available.',
          409:'Another operation is active. Wait for it to finish or cancel it.', 413:'The selected data exceeds this server’s limit.',
          428:'The retention policy changed. Reconnect, read it and acknowledge the current version.', 503:'The server is busy or this capability is unavailable.'};
        throw new WorkflowError(messages[response.status] ?? detail.message ?? 'The server rejected this operation.', {status:response.status, code:detail.code ?? 'request_failed', uncertain:mutation && response.status >= 500});
      }
      const data = await limitedBytes(response,limit);
      if (epoch !== this.#epoch) throw new StaleRequest();
      if (bytes) return {bytes:data, mediaType:response.headers.get('content-type') ?? 'application/octet-stream'};
      try { return JSON.parse(new TextDecoder().decode(data)); } catch { throw new WorkflowError('The server returned an unexpected response.', {uncertain:mutation}); }
    } catch (e) {
      if (epoch !== this.#epoch) throw new StaleRequest();
      if (e instanceof WorkflowError) throw e;
      throw new WorkflowError('The connection ended before the response was received.', {code:'connection_lost', uncertain:mutation});
    } finally { clearTimeout(timer); this.#requests.delete(controller); }
  }
  #report(e) {
    if (e instanceof StaleRequest) return;
    if (e.status === 401) this.disconnect();
    const message = e.message + (e.uncertain ? ' The operation may have completed. Refresh the study list and status before retrying.' : '');
    this.#set({error:{message, code:e.code ?? 'request_failed', uncertain:Boolean(e.uncertain)}, message});
  }
  async #work(message, action) {
    if (this.state.busy) throw new WorkflowError('Wait for the current request to finish.', {code:'client_busy'});
    const epoch = this.#epoch; this.#reads++; this.#set({busy:true, error:null, message});
    try { const value = await action(); if (epoch !== this.#epoch) return; this.#schedule(); return value; }
    catch (e) { this.#report(e); if (!(e instanceof StaleRequest)) throw e; }
    finally { if (epoch === this.#epoch) this.#set({busy:false}); }
  }
  async connect(token) {
    this.disconnect();
    if (!token || token.length > 4096 || /[\r\n]/.test(token)) throw new WorkflowError('Enter a valid access token.');
    this.#token = token;
    try {
      return await this.#work('Connecting…', async () => {
        // A host may allow only one control request at a time.
        const studies = await this.#request('/v1/exams');
        const policy = await this.#request('/v1/exam-policy',{publicRequest:true});
        const capabilities = await this.#request('/v1/capabilities',{publicRequest:true});
        const document = await this.#request('/v1/openapi.json',{publicRequest:true});
        this.#set({connected:true, policy, capabilities, studies, limits:document['x-hemo-limits'], message:'Connected. Open a study or upload a scan.'});
      });
    } catch (e) { this.#token = ''; throw e; }
  }
  newStudy() { if (this.state.busy) return; this.#clearScope(); this.#set({message:'Choose the DICOM files for one study.'}); }
  async refreshStudies() {
    try { const studies = await this.#request('/v1/exams'); this.#set({studies}); return studies; } catch (e) { this.#report(e); throw e; }
  }
  async openStudy(examId) {
    if (this.state.busy) return; this.#clearScope();
    return this.#work('Opening study…',async () => { const exam = await this.#request(`/v1/exams/${id(examId)}`); this.#apply(exam); this.#set({message:'Study loaded.'}); return exam; });
  }
  #apply(exam) {
    this.#reads++; const models = exam.solid_models ?? [], meshes = exam.meshes ?? [];
    const meshId = meshes.some(m=>m.mesh_id === this.state.meshId) ? this.state.meshId : meshes.at(-1)?.mesh_id ?? null;
    const modelId = models.some(m => m.model_id === this.state.modelId) ? this.state.modelId : models.at(-1)?.model_id ?? null;
    const model = models.find(m => m.model_id === modelId);
    const runId = model?.runs.some(r => r.run_id === this.state.runId) ? this.state.runId : model?.runs.at(-1)?.run_id ?? null;
    const run = model?.runs.find(r => r.run_id === runId);
    const message = working.has(exam.status) ? 'The scan preview is processing on the server.' : working.has(exam.anatomy?.status) ? 'The segmentation is processing on the server.' :
      meshes.some(m => working.has(m.status)) ? 'The server is meshing the reviewed anatomy.' : models.some(m => working.has(m.status)) ? 'The mechanics model is being prepared.' : models.some(m => m.runs.some(r => working.has(r.status))) ? 'A simulation trial is running. Its status updates automatically.' :
      exam.anatomy?.status === 'ready' && exam.anatomy.review === 'pending' ? 'Anatomy is prepared. Inspect it and record your review.' : run?.status === 'failed' ? 'The selected trial failed. Its available diagnostics are retained.' :
      run?.status === 'completed_unvalidated' ? 'The selected trial completed. Inspect its unvalidated research result.' : model?.status === 'failed' ? 'Model preparation failed. Inspect its preparation log.' :
      model?.status === 'ready' ? 'The mechanics model is prepared for a research trial.' : exam.anatomy?.status === 'failed' ? 'Segmentation preparation failed. Check alignment and the supported labelmap format.' :
      exam.status === 'preview_ready' ? 'The scan preview is ready to inspect.' : 'Study loaded. Choose an image group and prepare a preview.';
    this.#set({exam, modelId, runId, meshId, message, error:null});
  }
  async refresh() {
    if (!this.state.exam) return;
    const seq = ++this.#reads, examId = this.state.exam.exam_id;
    try { const exam = await this.#request(`/v1/exams/${id(examId)}`); if (seq === this.#reads) this.#apply(exam); this.#schedule(); return exam; }
    catch (e) { this.#report(e); if (!(e instanceof StaleRequest)) throw e; }
  }
  #schedule() {
    if (!this.#autoPoll || this.#timer) return;
    if (!activeExam(this.state.exam)) { this.#pollUntil = 0; return; }
    if (!this.#pollUntil) this.#pollUntil = Date.now() + 20*60*1000;
    if (Date.now() > this.#pollUntil) { this.#set({pollPaused:true, message:'Automatic status checks paused. Refresh to check the server job.'}); return; }
    this.#timer = setTimeout(async () => { this.#timer = null; try { await this.refresh(); } catch {} this.#schedule(); },1500);
  }
  selectMesh(meshId) { if (!this.state.busy && this.state.exam?.meshes?.some(m=>m.mesh_id===meshId)) this.#set({meshId}); }
  get mesh() { return this.state.exam?.meshes?.find(m=>m.mesh_id===this.state.meshId) ?? null; }
  async generateMesh(acknowledged) {
    if (!acknowledged) throw new WorkflowError('Acknowledge the current retention policy.');
    return this.#work('Starting anatomy meshing…',async()=>{const mesh=await this.#request(`${this.#examPath()}/meshes`,{method:'POST',json:{anatomy_id:this.state.exam?.anatomy?.anatomy_id},policy:true});this.#set({meshId:mesh.mesh_id});await this.refresh();return mesh;});
  }
  async cancelMesh() { return this.#work('Cancelling meshing…',async()=>{await this.#request(`${this.#examPath()}/meshes/${id(this.mesh?.mesh_id)}/job`,{method:'DELETE'});await this.refresh();}); }
  async deleteMesh() { return this.#work('Deleting the generated mesh…',async()=>{await this.#request(`${this.#examPath()}/meshes/${id(this.mesh?.mesh_id)}`,{method:'DELETE'});await this.refresh();}); }
  selectModel(modelId) { if (this.state.busy) return; if (!this.state.exam?.solid_models.some(m => m.model_id === modelId)) return; const m = this.state.exam.solid_models.find(m => m.model_id === modelId); this.#set({modelId,runId:m.runs.at(-1)?.run_id ?? null}); }
  selectRun(runId) { if (this.state.busy) return; if (this.model?.runs.some(r => r.run_id === runId)) this.#set({runId}); }
  get model() { return this.state.exam?.solid_models.find(m => m.model_id === this.state.modelId) ?? null; }
  get run() { return this.model?.runs.find(r => r.run_id === this.state.runId) ?? null; }
  #examPath() { return `/v1/exams/${id(this.state.exam?.exam_id)}`; }
  #checkUpload(files, extra = 4096) {
    const size = files.reduce((sum,file) => sum+file.size+512,extra);
    if (size > (this.state.limits?.upload_bytes ?? 500_000_000)) throw new WorkflowError('The selected files exceed this server’s upload limit.',{code:'upload_limit'});
  }
  async uploadExam(files, source, acknowledged, cineGrouping = 'exact_timing') {
    if (!acknowledged) throw new WorkflowError('Read and acknowledge the retention policy before uploading.');
    if (!files.length || files.length > 4096) throw new WorkflowError('Choose between 1 and 4096 DICOM files.');
    if (!['exact_timing','nominal_cardiac_cycle_bins'].includes(cineGrouping)) throw new WorkflowError('Select a supported cardiac timing interpretation.');
    this.#checkUpload(files); const form = new FormData(); form.append('options',new Blob([JSON.stringify({...source,cine_grouping:cineGrouping})],{type:'application/json'}));
    for (const file of files) form.append('dicom',file,'image.dcm');
    return this.#work('Uploading and inspecting the scan…',async () => { const exam = await this.#request('/v1/exams',{method:'POST',body:form,policy:true}); this.#apply(exam); await this.refreshStudies(); this.#set({message:'Scan uploaded. Select its image group and build a preview.'}); return exam; });
  }
  async preview(series) { return this.#work('Starting scan preview…',async () => {const exam = await this.#request(`${this.#examPath()}/preview`,{method:'POST',json:{series_id:series}}); this.#apply(exam); return exam;}); }
  async cancelPreview() { return this.#work('Cancelling scan preview…',async () => {const exam = await this.#request(`${this.#examPath()}/preview`,{method:'DELETE'}); this.#apply(exam);}); }
  async importAnatomy(file, options, acknowledged) {
    if (!acknowledged) throw new WorkflowError('Acknowledge the current retention policy.');
    this.#checkUpload([file]); const form = new FormData(); form.append('options',new Blob([JSON.stringify(options)],{type:'application/json'})); form.append('labelmap',file,'labelmap.nrrd');
    return this.#work('Importing the segmentation…',async () => { const exam = await this.#request(`${this.#examPath()}/anatomy`,{method:'POST',body:form,policy:true}); this.#apply(exam); return exam; });
  }
  async reviewAnatomy(review) { return this.#work('Saving anatomy review…',async () => {const exam = await this.#request(`${this.#examPath()}/anatomy/${id(this.state.exam?.anatomy?.anatomy_id)}/review`,{method:'PUT',json:review}); this.#apply(exam); return exam;}); }
  async cancelAnatomy() { return this.#work('Cancelling anatomy preparation…',async () => {const exam = await this.#request(`${this.#examPath()}/anatomy/${id(this.state.exam?.anatomy?.anatomy_id)}/job`,{method:'DELETE'}); this.#apply(exam);}); }
  async prepareModel(mesh, setup, acknowledged, meshId = null) {
    if (!acknowledged) throw new WorkflowError('Acknowledge the current retention policy.');
    const setupFile = setup instanceof Blob ? setup : new Blob([JSON.stringify(setup)],{type:'application/json'});
    if (setupFile.size > 16_000_000) throw new WorkflowError('Choose a setup file up to 16 MB.');
    if (meshId) {
      id(meshId); const selected=this.state.exam?.meshes?.find(m=>m.mesh_id===meshId);
      if (mesh || selected?.status!=='ready' || selected.anatomy_id!==this.state.exam?.anatomy?.anatomy_id) throw new WorkflowError('Select a ready generated mesh from this anatomy revision.');
    } else if (!mesh) throw new WorkflowError('Choose a matching volume mesh.');
    this.#checkUpload(mesh ? [mesh,setupFile] : [setupFile]);
    const form = new FormData(); form.append('options',new Blob([JSON.stringify({anatomy_id:this.state.exam?.anatomy?.anatomy_id,...(meshId ? {mesh_id:meshId} : {})})],{type:'application/json'})); if (mesh) form.append('mesh',mesh,'mesh.vtu'); form.append('setup',setupFile,'setup.json');
    return this.#work('Preparing the simulation model…',async () => {const m = await this.#request(`${this.#examPath()}/solid-models`,{method:'POST',body:form,policy:true}); this.#set({modelId:m.model_id,runId:null}); await this.refresh(); return m;});
  }
  async runModel(settings) { return this.#work('Starting the simulation…',async () => {const r = await this.#request(`${this.#examPath()}/solid-models/${id(this.model?.model_id)}/runs`,{method:'POST',json:settings}); this.#set({runId:r.run_id}); await this.refresh(); return r;}); }
  async cancelModel() { return this.#work('Cancelling model preparation…',async () => {await this.#request(`${this.#examPath()}/solid-models/${id(this.model?.model_id)}/preparation`,{method:'DELETE'}); await this.refresh();}); }
  async cancelRun() { return this.#work('Cancelling the simulation…',async () => {await this.#request(`${this.#examPath()}/solid-models/${id(this.model?.model_id)}/runs/${id(this.run?.run_id)}`,{method:'DELETE'}); await this.refresh();}); }
  async deleteModel() { return this.#work('Deleting the model and its trials…',async () => {await this.#request(`${this.#examPath()}/solid-models/${id(this.model?.model_id)}`,{method:'DELETE'}); await this.refresh(); await this.refreshStudies();}); }
  async deleteExam() { return this.#work('Deleting the study…',async () => {await this.#request(this.#examPath(),{method:'DELETE'}); this.#set({exam:null,modelId:null,runId:null,meshId:null}); await this.refreshStudies(); this.#set({message:'Study deleted.'});}); }
  async artifact(options, info, {preview = false} = {}) {
    const epoch = this.#epoch;
    const path = artifactPath(this.state.exam?.exam_id,options,info.artifact);
    const cap = Math.min(preview ? 64_000_000 : 500_000_000,this.state.limits?.export_bytes ?? 500_000_000);
    if (info.bytes > cap) throw new WorkflowError(preview ? 'This preview is too large for the embedded viewer. Download it instead.' : 'This artifact exceeds the browser download limit.');
    const result = await this.#request(path,{bytes:true,limit:cap});
    if (result.bytes.length !== info.bytes) throw new WorkflowError('The artifact size does not match its retained record.');
    if (!globalThis.crypto?.subtle) throw new WorkflowError('Use localhost or HTTPS to verify artifact hashes in this browser.');
    const digest = await globalThis.crypto.subtle.digest('SHA-256',result.bytes);
    const hex = Array.from(new Uint8Array(digest),x=>x.toString(16).padStart(2,'0')).join('');
    if (epoch !== this.#epoch) throw new StaleRequest();
    if (hex !== info.sha256) throw new WorkflowError('The artifact does not match its retained hash.');
    return result;
  }
}

export function pressureSetup({young,poisson,pressure,axis,offset,tolerance,assumptions,target = 'remaining',adjacentLabel}) {
  const values = [young,poisson,pressure,offset,tolerance].map(Number);
  if (values.some(v=>!Number.isFinite(v)) || ![0,1,2].includes(Number(axis)) || !String(assumptions).trim()) throw new WorkflowError('Complete the material, support, pressure and assumptions.');
  if ([young,poisson,pressure,offset,tolerance].some(v => String(v).trim() === '') || values[0] < 1 || values[0] > 1e12 || values[1] < -.9 || values[1] > .49 || values[2] === 0 || Math.abs(values[2]) > 1e10 || values[4] <= 0 || values[4] > 1e-5 || new TextEncoder().encode(String(assumptions).trim()).length > 512) throw new WorkflowError('Check the material ranges, nonzero pressure, support tolerance and assumptions.');
  const origin = [0,0,0], normal = [0,0,0]; origin[Number(axis)] = values[3]; normal[Number(axis)] = 1;
  if (!['remaining','interface'].includes(target)) throw new WorkflowError('Select a supported pressure target.');
  const region = Number(adjacentLabel);
  if (target === 'interface' && (String(adjacentLabel ?? '').trim() === '' || !Number.isSafeInteger(region) || region < -2147483648 || region > 4294967295)) throw new WorkflowError('Supply the neighboring region’s integer label from the imported segmentation.');
  const selection = target === 'interface' ? {type:'surface_interface',adjacent_label:region} : {type:'remaining'};
  return {schema:'heart-anatomy-solid-setup-v1',coordinate_units:'m',young_modulus_pa:values[0],poisson_ratio:values[1],acknowledge_research_only:true,
    assumptions:[String(assumptions).trim()],boundaries:[{selection:{type:'plane',origin_m:origin,normal,tolerance_m:values[4]},condition:{type:'zero_displacement',directions:[true,true,true]}},
      {selection,condition:{type:'normal_traction',outward_pa:-values[2]}}]};
}
