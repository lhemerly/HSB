import {Workbench, WorkflowError, activeExam, pressureSetup} from './client.mjs';

export const statusLabel = value => ({uploaded:'Uploaded',preview_processing:'Building preview',preview_ready:'Preview ready',preview_failed:'Preview failed',
  processing:'Preparing anatomy',preparing:'Preparing model',ready:'Ready',running:'Running',cancel_requested:'Cancelling',cancelled:'Cancelled',failed:'Failed',completed_unvalidated:'Completed · unvalidated'}[value] ?? 'Not prepared');
const working = value => ['preview_processing','processing','preparing','running','cancel_requested'].includes(value);
const bytesLabel = n => n > 1e6 ? `${(n/1e6).toFixed(1)} MB` : `${Math.ceil(n/1000)} kB`;
const sourceLabel = kind => ({provided_exam:'Provided exam',public_research:'Public research',synthetic:'Synthetic'}[kind] ?? 'Study');

export function bridgeSource(channel, names) {
  return `document.addEventListener('click',event=>{const link=event.target.closest('a[href]');if(!link)return;const name=link.getAttribute('href');if(/^(blob:|data:)/.test(name))return;event.preventDefault();if(${JSON.stringify(names)}.includes(name))parent.postMessage({type:'heart-artifact-download',channel:${JSON.stringify(channel)},artifact:name},'*');},true);`;
}
export function frameDocument(html, nonce, channel, names, Parser = globalThis.DOMParser) {
  if (!/^[a-f0-9]{64}$/.test(nonce)) throw new WorkflowError('The isolated viewer could not be initialized. Reload this page.');
  const doc = new Parser().parseFromString(html,'text/html');
  for (const element of doc.querySelectorAll('script[src],iframe,object,embed,base,form,meta[http-equiv="refresh"],link')) element.remove();
  const policy = doc.createElement('meta'); policy.httpEquiv = 'Content-Security-Policy';
  policy.content = `default-src 'none'; script-src 'nonce-${nonce}'; style-src 'unsafe-inline'; img-src data: blob:; connect-src 'none'; object-src 'none'; base-uri 'none'; form-action 'none'`;
  doc.head.prepend(policy);
  for (const script of doc.querySelectorAll('script')) script.setAttribute('nonce',nonce);
  const bridge = doc.createElement('script'); bridge.setAttribute('nonce',nonce); bridge.textContent = bridgeSource(channel,names); doc.body.append(bridge);
  return '<!doctype html>\n'+doc.documentElement.outerHTML;
}

export function mount(document, {fetch = globalThis.fetch.bind(globalThis), confirm = globalThis.confirm.bind(globalThis), client:providedClient} = {}) {
  const $ = name => document.getElementById(name), root = $('workbench');
  let step = 'scan', scope = -1, listKey = '', runKey = '', frame = null, downloading = false, previewSerial = 0;
  const client = providedClient ?? new Workbench({fetch,onChange:render});
  const tell = (message,error = false) => { $('message').textContent = message; $('message').classList.toggle('error',error); };
  const safe = fn => async event => { event?.preventDefault?.(); try { await fn(event); } catch (e) { if (e.name !== 'StaleRequest') tell(e.message,true); } };
  const button = (text, action, className = '') => { const b = document.createElement('button'); b.type = 'button'; b.textContent = text; b.className = className; b.addEventListener('click',safe(action)); return b; };
  function showStep(name) {
    step = name;
    for (const tab of document.querySelectorAll('[data-step]')) { const selected = tab.dataset.step === name; tab.setAttribute('aria-selected',String(selected)); $('pane-'+tab.dataset.step).hidden = !selected; }
  }
  function clearView() {
    previewSerial++; frame = null; $('viewer').srcdoc = ''; $('viewer').hidden = true; $('viewer-empty').hidden = false; $('clear-view').hidden = true;
    $('viewer-title').textContent = 'Your scan, anatomy and results'; $('viewer-kind').textContent = 'No view';
    $('viewer-note').textContent = 'Views load only after an authenticated artifact request and hash check.';
  }
  function badge(name, value, text) {
    const el = $(name); el.textContent = text ?? statusLabel(value);
    el.className = 'badge '+(value?.includes('failed') || value === 'failed' ? 'failed' : value === 'ready' || value === 'preview_ready' ? 'success' : value === 'completed_unvalidated' || working(value) ? '' : 'neutral');
  }
  function options(select, values, selected) {
    const key = JSON.stringify(values); if (select.dataset.options !== key) {
      select.replaceChildren(...values.map(([value,text]) => { const o = document.createElement('option'); o.value = value; o.textContent = text; return o; })); select.dataset.options = key;
    }
    if (selected != null) select.value = selected;
  }
  function modelOptions(state) {
    return (state.exam?.solid_models ?? []).map((m,index) => [m.model_id,`Model ${index+1} · ${statusLabel(m.status)}`]);
  }
  function render(state = client.state) {
    const exam = state.exam, anatomy = exam?.anatomy, model = client.model, run = client.run;
    if (scope !== state.scope) {
      scope = state.scope; clearView(); showStep('scan'); listKey = ''; runKey = '';
      for (const name of ['upload-form','anatomy-form','review-form','model-form','run-form']) $(name).reset();
      $('dicom-count').textContent = 'Select files from the study folder.'; setupMode();
    }
    if (!state.connected) { $('policy-ack').checked = false; clearView(); }
    $('connect-form').querySelector('button').disabled = state.busy;
    $('auth-card').hidden = state.connected; $('disconnect').hidden = !state.connected;
    $('connection-state').textContent = state.connected ? 'Connected' : 'Not connected'; $('connection-dot').classList.toggle('connected',state.connected);
    $('workspace').disabled = !state.connected; $('policy-ack').disabled = !state.connected;
    $('policy-text').textContent = state.policy?.disclosure ?? 'Connect to read this server’s current retention policy.';
    $('new-study').disabled = !state.connected || state.busy; $('refresh-studies').disabled = !state.connected || state.busy;
    $('refresh-status').disabled = !exam || state.busy; $('delete-study').hidden = !exam; $('delete-study').disabled = state.busy || activeExam(exam);
    $('message').classList.toggle('busy',state.busy); tell(state.message,Boolean(state.error));
    $('study-title').textContent = exam ? exam.source.reference || `${sourceLabel(exam.source.kind)} · ${exam.input_files} files` : 'Start with a scan. Keep every modeling choice visible.';
    $('study-id').textContent = exam ? `Study ${exam.exam_id}` : 'No study selected';
    $('native-state').textContent = !state.connected ? 'Static mechanics' : state.capabilities?.exams.native_static_solid_jobs ? '● CPU simulation available' : 'Imaging · simulation unavailable';
    const studiesKey = JSON.stringify([state.studies,exam?.exam_id,state.busy]);
    if (studiesKey !== listKey) {
      listKey = studiesKey;
      const nodes = state.studies.map(s => { const b = button('',() => client.openStudy(s.exam_id),'study-item'); b.disabled = state.busy; b.setAttribute('aria-current',String(s.exam_id === exam?.exam_id));
        const title = document.createElement('strong'); title.textContent = s.source.reference || `${sourceLabel(s.source.kind)} · ${s.exam_id.slice(0,8)}`;
        const detail = document.createElement('small'); detail.textContent = `${s.input_files} files · ${s.model_count} models${s.processing ? ' · processing' : ''}`; b.append(title,detail); return b; });
      if (!nodes.length) { const text = document.createElement('p'); text.className = 'muted small'; text.textContent = state.connected ? 'No studies yet. Start with a scan.' : 'Connect to open your studies.'; nodes.push(text); }
      $('study-list').replaceChildren(...nodes);
    }
    for (const tab of document.querySelectorAll('[data-step]')) tab.disabled = !state.connected || (tab.dataset.step !== 'scan' && !exam);
    $('upload-form').hidden = Boolean(exam); $('scan-controls').hidden = !exam;
    badge('scan-status',exam?.status,exam ? undefined : 'No study');
    options($('series'),exam?.series.map(s=>[s.series_id,`${s.modality} · ${s.files} files${s.matrix ? ' · '+s.matrix.join(' × ') : ''}${s.temporal_position != null ? ' · temporal '+s.temporal_position : ''}${s.trigger_time_ms != null ? ' · trigger '+s.trigger_time_ms+' ms' : ''}${s.cardiac_phase ? ` · nominal phase ${s.cardiac_phase.index}/${s.cardiac_phase.count} · RR ${s.cardiac_phase.nominal_interval_range_ms.join('–')} ms` : ''}`]) ?? [],exam?.selected_series ?? (exam?.series.length === 1 ? exam.series[0].series_id : undefined));
    $('build-preview').disabled = !exam || state.busy || activeExam(exam); $('show-scan').disabled = !exam?.artifacts.some(a=>a.artifact === 'preview.html');
    $('cancel-preview').hidden = !['preview_processing','cancel_requested'].includes(exam?.status); $('cancel-preview').disabled = state.busy;
    badge('anatomy-status',anatomy?.status,anatomy?.status === 'ready' ? anatomy.review === 'caller_attested' ? 'Caller reviewed' : 'Review needed' : undefined);
    $('import-anatomy').disabled = !exam || state.busy || activeExam(exam);
    $('show-anatomy').disabled = anatomy?.status !== 'ready'; $('cancel-anatomy').hidden = !working(anatomy?.status); $('cancel-anatomy').disabled = state.busy;
    $('anatomy-metrics').textContent = anatomy?.summary ? `${anatomy.summary.selected_voxels.toLocaleString()} selected voxels · ${anatomy.summary.surface_vertices.toLocaleString()} surface vertices · ${anatomy.summary.closed_surface ? 'closed surface' : 'open surface'}` : '';
    const interfaces=anatomy?.summary?.surface_interfaces; $('interface-hint').textContent = interfaces ? `Neighboring labels: ${interfaces.regions.map(r=>`${r.adjacent_label} (${r.triangles} triangles)`).join(', ')}. ${interfaces.unclassified_triangles} unclassified triangles. Choose the supplied cavity region; other faces remain unloaded.` : 'No region interfaces retained. Import a multi-region segmentation to target a cavity; interface selection leaves other faces unloaded.';
    $('review-form').hidden = anatomy?.status !== 'ready' || anatomy?.review === 'caller_attested';
    $('review-form').querySelector('button').disabled = state.busy || activeExam(exam);
    badge('model-status',model?.status); badge('run-status',run?.status,run ? undefined : 'No run');
    const native = state.capabilities?.exams.native_static_solid_jobs;
    const meshing = state.capabilities?.exams.native_meshing_jobs, mesh = client.mesh;
    $('generate-mesh').disabled = !meshing || state.busy || activeExam(exam) || anatomy?.status !== 'ready' || anatomy?.review !== 'caller_attested';
    $('meshing-hint').textContent = meshing ? 'Generate an exact-boundary research volume from the reviewed surface. Source snapshots and diagnostics remain retained.' : 'Meshing is unavailable on this host. You can upload a matching prepared volume.';
    options($('mesh-select'),(exam?.meshes ?? []).map((m,i)=>[m.mesh_id,`Mesh ${i+1} · ${m.status === 'processing' ? 'Meshing' : statusLabel(m.status)}`]),state.meshId);
    $('retained-meshes').hidden = !mesh; $('mesh-select').disabled = state.busy;
    badge('mesh-status',mesh?.status,mesh?.status === 'processing' ? 'Meshing' : mesh ? undefined : 'No mesh');
    $('mesh-summary').textContent = mesh?.summary ? `${mesh.summary.vertices.toLocaleString()} vertices · ${mesh.summary.tetrahedra.toLocaleString()} tetrahedra. ${mesh.anatomy_id === anatomy?.anatomy_id ? 'Matches this anatomy revision.' : 'Uses an earlier anatomy revision; choose a current mesh for a new model.'}` : mesh?.status === 'failed' ? `Meshing failed (${String(mesh.failure).replaceAll('_',' ')}). Inspect its retained diagnostics.` : mesh?.status === 'cancelled' ? 'Meshing was cancelled. Available inputs and diagnostics remain retained.' : '';
    $('cancel-mesh').hidden = !working(mesh?.status); $('cancel-mesh').disabled = state.busy;
    $('delete-mesh').hidden = !mesh; $('delete-mesh').disabled = state.busy || activeExam(exam);
    $('generated-mesh-option').disabled = !meshing && !(exam?.meshes?.length);
    if (!meshing && !exam?.meshes?.length && $('mesh-source').value === 'generated') $('mesh-source').value = 'file';
    const generated = $('mesh-source').value === 'generated';
    $('mesh-file-fields').hidden = generated; $('volume-mesh').disabled = generated; $('volume-mesh').required = !generated;
    artifacts('mesh-artifacts',{mesh:mesh?.mesh_id},mesh?.artifacts);

    $('prepare-model').disabled = !native || state.busy || activeExam(exam) || anatomy?.status !== 'ready' || anatomy?.review !== 'caller_attested' || (generated && (mesh?.status !== 'ready' || mesh.anatomy_id !== anatomy?.anatomy_id));
    $('cancel-model').hidden = !working(model?.status); $('cancel-model').disabled = state.busy;
    $('delete-model').hidden = !model; $('delete-model').disabled = state.busy || activeExam(exam);
    $('model-select').disabled = state.busy; $('model-select-prepare').disabled = state.busy;
    options($('model-select'),modelOptions(state),state.modelId);
    options($('model-select-prepare'),modelOptions(state),state.modelId); $('retained-models').hidden = !model;
    $('model-origin').textContent = !model ? 'Prepare a reviewed anatomy and matching volume first.' : model.anatomy_id !== anatomy?.anatomy_id ? 'This model uses an earlier anatomy revision. Its surface, report and caller-review snapshot are preserved.' : 'This model retains the current anatomy revision and its explicit research assumptions.';
    $('start-run').disabled = !native || state.busy || activeExam(exam) || model?.status !== 'ready';
    $('cancel-run').hidden = !working(run?.status); $('cancel-run').disabled = state.busy;
    const runsKey = JSON.stringify([model?.model_id,model?.runs,state.runId]);
    if (runsKey !== runKey) { runKey = runsKey; const nodes = (model?.runs ?? []).map((r,index) => {
      const b = button('',() => client.selectRun(r.run_id),r.run_id === state.runId ? 'selected' : '');
      const title = document.createElement('span'); title.textContent = `Trial ${index+1} · ${r.settings.linear_backend}`;
      const mark = document.createElement('span'); mark.className = 'badge '+(r.status === 'failed' ? 'failed' : 'neutral'); mark.textContent = statusLabel(r.status); b.append(title,mark); return b;
    }); if (!nodes.length) { const p = document.createElement('p'); p.className = 'muted small'; p.textContent = 'Each trial retains its inputs and diagnostics.'; nodes.push(p); } $('run-list').replaceChildren(...nodes); }
    $('run-outcome').textContent = run?.status === 'failed' ? `This trial failed (${String(run.failure).replaceAll('_',' ')}). Inspect its logs; no deformation result is available.` : run?.status === 'cancelled' ? 'The trial was cancelled. Its available inputs and diagnostics remain retained.' : run?.status === 'completed_unvalidated' ? 'Execution and output-integrity checks completed. Physical and medical validation remain unestablished.' : working(run?.status) ? 'The server is processing this trial. You can cancel it or leave this page and reopen the study later.' : 'The solver applies your material, support and surface-load assumptions.';
    $('open-result').hidden = run?.status !== 'completed_unvalidated'; $('show-result').disabled = run?.status !== 'completed_unvalidated';
    $('result-summary').textContent = run ? `Selected trial: ${statusLabel(run.status)}. ${run.status === 'completed_unvalidated' ? 'Inspect the static response and retained data.' : 'Return to Simulation to inspect its status and diagnostics.'}` : 'Select a completed trial to inspect its deformation and download the retained data.';
    $('scan-mark').textContent = exam?.status === 'preview_ready' ? '✓' : '';
    $('anatomy-mark').textContent = anatomy?.review === 'caller_attested' ? '✓' : '';
    $('model-mark').textContent = model?.status === 'ready' ? '✓' : '';
    $('simulation-mark').textContent = run?.status === 'completed_unvalidated' ? '✓' : '';
    $('results-mark').textContent = run?.status === 'completed_unvalidated' ? '•' : '';
    artifacts('scan-artifacts',{},exam?.artifacts);
    artifacts('anatomy-artifacts',{anatomy:anatomy?.anatomy_id},anatomy?.artifacts);
    artifacts('model-artifacts',{model:model?.model_id},model?.artifacts);
    artifacts('run-artifacts',{model:model?.model_id,run:run?.run_id},run?.artifacts);
    artifacts('result-artifacts',{model:model?.model_id,run:run?.run_id},run?.artifacts);
    if (frame && (frame.scope !== state.scope || frame.model && frame.model !== state.modelId || frame.run && frame.run !== state.runId || frame.anatomy && frame.anatomy !== anatomy?.anatomy_id)) clearView();
    for (const name of ['upload-study']) $(name).disabled = !state.connected || state.busy;
  }
  function artifacts(container, selection, infos = []) {
    const node = $(container), key = JSON.stringify([selection,infos,downloading]);
    if (node.dataset.items === key) return; node.dataset.items = key;
    node.replaceChildren(...(infos ?? []).map(info => { const b = button(info.artifact.split('/').at(-1),() => download(selection,info)); b.title = `Download ${info.artifact} · ${bytesLabel(info.bytes)}`; b.disabled = downloading; return b; }));
  }
  async function download(selection, info) {
    if (downloading) return; downloading = true; render();
    const initial = client.state.scope;
    try { tell(`Checking and downloading ${info.artifact.split('/').at(-1)}…`); const result = await client.artifact(selection,info);
      if (initial !== client.state.scope) return;
      const url = URL.createObjectURL(new Blob([result.bytes],{type:result.mediaType}));
      const a = document.createElement('a'); a.href = url; a.download = info.artifact.split('/').at(-1); a.hidden = true; document.body.append(a); a.click(); a.remove(); setTimeout(()=>URL.revokeObjectURL(url),10_000);
      tell('Download prepared.');
    } finally { downloading = false; render(); }
  }
  async function preview(selection, infos, name, title, kind) {
    const info = infos?.find(i=>i.artifact === name); if (!info) throw new WorkflowError('This preview is not available yet.');
    const initial = client.state.scope, serial = ++previewSerial; tell('Loading and verifying the 3D view…');
    const result = await client.artifact(selection,info,{preview:true});
    if (initial !== client.state.scope || serial !== previewSerial || selection.model && selection.model !== client.state.modelId || selection.run && selection.run !== client.state.runId || selection.anatomy && selection.anatomy !== client.state.exam?.anatomy?.anatomy_id) return;
    const channel = crypto.randomUUID();
    $('viewer').srcdoc = frameDocument(new TextDecoder().decode(result.bytes),root.dataset.frameNonce,channel,infos.map(i=>i.artifact));
    frame = {scope:initial,channel,selection,infos,...selection}; $('viewer').hidden = false; $('viewer-empty').hidden = true; $('clear-view').hidden = false;
    $('viewer-title').textContent = title; $('viewer-kind').textContent = kind;
    $('viewer-note').textContent = 'Verified artifact · isolated interactive view · research use'; tell('View loaded.');
  }
  function setupMode() {
    const file = $('setup-mode').value === 'file'; $('pressure-fields').hidden = file; $('setup-file-fields').hidden = !file;
    for (const field of $('pressure-fields').querySelectorAll('input,select,textarea')) field.disabled = file;
    $('pressure-region').disabled = file || $('pressure-target').value !== 'interface';
    $('setup-file').required = file; $('setup-file').disabled = !file;
  }
  for (const tab of document.querySelectorAll('[data-step]')) tab.addEventListener('click',()=>showStep(tab.dataset.step));
  $('connect-form').addEventListener('submit',safe(async () => { const token = $('access-token').value; $('access-token').value = ''; await client.connect(token); }));
  $('disconnect').addEventListener('click',()=>client.disconnect()); $('new-study').addEventListener('click',()=>client.newStudy());
  $('refresh-studies').addEventListener('click',safe(()=>client.refreshStudies())); $('refresh-status').addEventListener('click',safe(()=>client.refresh()));
  $('dicom-files').addEventListener('change',()=>{const files = [...$('dicom-files').files]; $('dicom-count').textContent = `${files.length} files · ${bytesLabel(files.reduce((n,f)=>n+f.size,0))}`;});
  $('upload-form').addEventListener('submit',safe(()=>client.uploadExam([...$('dicom-files').files],{kind:$('source-kind').value,reference:$('study-reference').value.trim() || null,license:null},$('policy-ack').checked,$('cine-grouping').value)));
  $('build-preview').addEventListener('click',safe(()=>client.preview($('series').value))); $('cancel-preview').addEventListener('click',safe(()=>client.cancelPreview()));
  $('show-scan').addEventListener('click',safe(()=>preview({},client.state.exam.artifacts,'preview.html','Scan intensity preview','SCAN')));
  $('anatomy-form').addEventListener('submit',safe(async () => {const file = $('labelmap').files[0]; if (!file) throw new WorkflowError('Choose a segmentation file.');
    await client.importAnatomy(file,{series_id:$('series').value,label:Number($('label').value),labelmap_scale_to_m:Number($('labelmap-units').value),structure:$('structure').value,source:{kind:client.state.exam.source.kind,reference:$('segmentation-reference').value.trim() || null,license:null}},$('policy-ack').checked);
  }));
  $('cancel-anatomy').addEventListener('click',safe(()=>client.cancelAnatomy()));
  $('show-anatomy').addEventListener('click',safe(()=>preview({anatomy:client.state.exam.anatomy.anatomy_id},client.state.exam.anatomy.artifacts,'preview.html','Selected-label anatomy','ANATOMY')));
  $('review-form').addEventListener('submit',safe(()=>client.reviewAnatomy({geometry_checked:$('geometry-checked').checked,anatomical_label_checked:$('label-checked').checked,limitations_acknowledged:$('review-limitations').checked})));
  $('setup-mode').addEventListener('change',setupMode);
  $('pressure-target').addEventListener('change',setupMode);
  $('generate-mesh').addEventListener('click',safe(()=>client.generateMesh($('policy-ack').checked)));
  $('mesh-select').addEventListener('change',()=>client.selectMesh($('mesh-select').value));
  $('mesh-source').addEventListener('change',()=>render(client.state));
  $('cancel-mesh').addEventListener('click',safe(()=>client.cancelMesh()));
  $('delete-mesh').addEventListener('click',safe(async()=>{if(confirm('Delete this generated mesh and its source snapshots? Existing model copies remain retained.')) await client.deleteMesh();}));
  $('model-form').addEventListener('submit',safe(async () => {
    if (!$('model-ack').checked) throw new WorkflowError('Acknowledge the research model scope.');
    const generated=$('mesh-source').value === 'generated', mesh = generated ? null : $('volume-mesh').files[0]; if (!generated && !mesh) throw new WorkflowError('Choose a matching volume mesh.');
    const meshId = generated ? client.mesh?.mesh_id : null;
    const scopeAtRead = client.state.scope, anatomyAtRead = client.state.exam?.anatomy?.anatomy_id;
    let setup;
    if ($('setup-mode').value === 'file') {const file = $('setup-file').files[0]; if (!file || file.size > 16_000_000) throw new WorkflowError('Choose a setup JSON file up to 16 MB.'); try {JSON.parse(await file.text());} catch {throw new WorkflowError('The setup file is not valid JSON.');} setup = file;}
    else setup = pressureSetup({young:$('young').value,poisson:$('poisson').value,pressure:$('pressure').value,axis:$('support-axis').value,offset:$('support-offset').value,tolerance:$('support-tolerance').value,assumptions:$('assumptions').value,target:$('pressure-target').value,adjacentLabel:$('pressure-region').value});
    if (scopeAtRead !== client.state.scope || anatomyAtRead !== client.state.exam?.anatomy?.anatomy_id) return;
    await client.prepareModel(mesh,setup,$('policy-ack').checked,meshId);
  }));
  $('cancel-model').addEventListener('click',safe(()=>client.cancelModel()));
  $('delete-model').addEventListener('click',safe(async () => {if (confirm('Delete this model, its source snapshot and all retained trials?')) await client.deleteModel();}));
  $('model-select').addEventListener('change',()=>client.selectModel($('model-select').value));
  $('model-select-prepare').addEventListener('change',()=>client.selectModel($('model-select-prepare').value));
  $('run-form').addEventListener('submit',safe(()=>client.runModel({linear_backend:$('linear-backend').value,resource_profile:$('resource-profile').value,acknowledge_research_only:$('run-ack').checked})));
  $('cancel-run').addEventListener('click',safe(()=>client.cancelRun()));
  const showResult = async () => {showStep('results'); await preview({model:client.model.model_id,run:client.run.run_id},client.run.artifacts,'index.html','Static deformation response','UNVALIDATED RESULT');};
  $('open-result').addEventListener('click',safe(showResult)); $('show-result').addEventListener('click',safe(showResult));
  $('clear-view').addEventListener('click',clearView);
  $('delete-study').addEventListener('click',safe(async () => {if (confirm('Delete this study, its source images, models and all results?')) {clearView(); await client.deleteExam();}}));
  $('limitations').addEventListener('click',()=>$('scope-dialog').showModal()); $('scope-dialog').querySelector('.dialog-close').addEventListener('click',()=>$('scope-dialog').close());
  const message = safe(async event => {
    if (!frame || event.source !== $('viewer').contentWindow || event.origin !== 'null' || event.data?.type !== 'heart-artifact-download' || event.data.channel !== frame.channel) return;
    const info = frame.infos.find(i=>i.artifact === event.data.artifact); if (info) await download(frame.selection,info);
  });
  globalThis.addEventListener('message',message);
  globalThis.addEventListener('pagehide',()=>{clearView(); client.disconnect();});
  setupMode(); render(client.state); return {client,render,clearView};
}
if (typeof document !== 'undefined' && document.getElementById('workbench')) mount(document);
