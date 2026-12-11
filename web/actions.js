const busyButtons = new Set();
const toolIssues = new Map();
function computationKey(){return [S.project?.id||'',S.tool].join('/')}
function displayToolIssue(key,message){
  if(message)toolIssues.set(key,message);else toolIssues.delete(key);
  if(S.view!=='work'||key!==computationKey())return;
  const region=q('#computationIssue');if(!region)return;
  region.textContent=message?'本次操作反馈 · '+message:'';
  region.hidden=!message;
}
let pendingAfterCreate=null;
let nextQC=0;
function clearQCPreview(){S.preview=null;++nextQC;const region=q('#qcPreview');if(region)region.innerHTML=''}
function markChanged(){clearQCPreview();if(S.tool==='joint')invalidateJointReview();save()}
function dataSpec(action='analysis',libraries=S.draft.libraries){
  const libs=scientificLibraries(libraries);
  const spec={project:S.project?.id,action,libraries:libs,reference:selectedReference(action),params:{...S.draft.params}};
  if(spec.reference==='custom')spec.custom_reference=S.draft.custom_reference;
  return spec;
}
async function activateProject(p,preserve=false,draw=true){
  leaveSourceView();
  invalidateJointReview();
  const seq=++S.projectSeq;save();const d=preserve?structuredClone(S.draft):null;let source=p;
  try {const got=await api(query('/api/project',{project:p.id}));source=got.project||got}catch{}
  if(seq!==S.projectSeq)return;
  if(draw&&S.project)syncRoute(true);
  resetPageState();S.project=source;S.unavailableProject='';S.jobs=[];S.preview=null;S.error='';S.files=[];S.dir='';S.scope='project';S.scopeLibrary='';S.fileFilter='';S.fileError='';++S.fileSeq;++nextQC;
  if(S.view==='work'&&isDockView()){dock.left='stage';dock.right='jobs'}
  if(d){S.draft=d;save()}else restore(source.last_spec);
  try{localStorage.setItem('plant-sc-workbench.project',p.id)}catch{}
  if(draw)syncRoute();
  await pollJobs(false);if(seq!==S.projectSeq||!draw)return;if(S.view==='panes')await loadDock();else if(S.view==='files')await loadFiles();else if(S.view==='plots')await loadPlots();else render();
}
async function pollJobs(draw=true){
  const pid=S.project?.id;if(!pid)return;
  try{const r=await api(query('/api/jobs',{project:pid}));if(pid!==S.project?.id)return;
    const previous=S.jobs.map(j=>(j.state||j.status)+j.id).join('|');
    const priorStates=new Map(S.jobs.map(job=>[job.id,job.state||job.status]));
    S.jobs=Array.isArray(r)?r:r.jobs||[];
    const changes=S.jobs.filter(job=>priorStates.has(job.id)&&priorStates.get(job.id)!==(job.state||job.status));
    if(draw&&changes.length){
      const message=changes.map(job=>(jobNames[job.action]||job.action||'任务')+' '+(jobLabels[job.state||job.status]||job.state||job.status)).join('。');
      announce(message,changes.some(job=>(job.state||job.status)==='failed'));
    }
    if(draw&&S.view==='runs'){api('/api/queue').then(v=>{const el=q('#queueState');if(el)el.textContent='本机计算队列 · 并发上限 '+v.limit+' · 执行中 '+v.active+' · 等待 '+v.waiting}).catch(()=>{});if(q('#jobsList'))filterProjectJobs();else renderRuns()}
    if(draw&&isDockView())updateDockJobs(previous);
    if(draw&&S.view==='work'){
      const region=q('#lastJob');if(region)updateJobRegion(region,lastJobHTML());
      if(previous!==S.jobs.map(j=>j.state+j.id).join('|'))refreshStageJobs();
    }
  }catch(err){if(draw&&S.view==='runs')toast(err.message,true)}
}
async function pick(kind,process){
  try {const r=await api('/api/pick',{kind});if(r.path)await process(r.path)}
  catch(err){toast(err.message,true)}
}
function validateSpec(action){
  const libs=stageLibraries();
  validateInputSave();
  if(pendingSource())throw Error(pendingSource().message);
  if(!S.project)throw Error('请先创建或选择项目。');
  if(action==='build_reference'){
    const candidate=q('[data-param="genome_candidate"]')?.value;
    if(candidate&&!S.boot.reference_assets?.genome_candidates?.some(r=>r.id===candidate))throw Error('请选择当前目录中的参考版本。');
    if(!candidate&&(!param('fasta','')||!param('gtf','')))throw Error('请选择同一组装的 FASTA 和 GTF。');
    if(!param('ref_name','plant_reference'))throw Error('请填写参考名称。');
  }
  if(action==='build_reference'||standalone.includes(action))return;
  if(!libs.length)throw Error('请为当前工具选择输入文库。');
  if(['read_qc','quantify'].includes(action)&&libs.some(l=>l.kind!=='fastq'||!String(l.prefix||'').trim()))throw Error('请确认各 FASTQ 文库的样本前缀。');
  if(selectedReference(action)==='custom'&&!S.draft.custom_reference?.trim())throw Error('请选择自定义参考文件。');
}
function requireProject(callback){
  if(S.project)return callback();pendingAfterCreate=callback;showNewProject();q('#projErr').textContent='请先创建用于保存本次结果的项目。';
}
async function startJob(action,previewLayout=false){
  const tool=currentTool();
  if(!tool||action!==tool.action)throw Error('请选择已登记的单步工具。');
  validateSpec(action);
  const pid=S.project.id;
  const buildSpec=()=>{
    const current=dataSpec(action,standalone.includes(action)||action==='build_reference'?[]:stageLibraries());
    current.params=visibleToolParams(tool);
    if(!['quantify','qc'].includes(action)){current.reference='none';current.custom_reference=''}
    const attachments=({ambient:['filtered_path','clusters_tsv'],qc:['filtered_path'],merge:['filtered_path','qc_tsv','corrected_path','corrected_counts_layer','doublets_tsv','doublet_policy']})[action]||[];
    current.libraries=current.libraries.map(lib=>Object.fromEntries(Object.entries(lib).filter(([key])=>
      !['filtered_path','raw_path','corrected_path','corrected_counts_layer','clusters_tsv','qc_tsv','doublets_tsv','doublet_policy'].includes(key)||attachments.includes(key))));
    if(standalone.includes(action)){
      const src=moduleInput(),parent=q('#componentParent')?.value;
      if(src.mode==='file'?!src.file:!parent)throw Error('请为当前工具选择来源对象。');
      if(src.mode==='file')current.external_h5ad=src.file;
      else current.parent_job=parent;
    }
    return current;
  };
  const spec=buildSpec();
  const selectionAtPlan=sourceSelectionRevision;
  let previewBody;
  if(previewLayout){
    modalShow('预览读段布局','<div id="readsPreview" role="status">正在核对捕获与读段…</div>','reads-preview',true);
    previewBody=q('#readsPreview',dlg);
  }
  let plan;
  try{plan=await api('/api/tool-plan',spec)}
  catch(error){
    if(previewBody?.isConnected&&dlg.open)previewBody.textContent=error.message;
    throw error;
  }
  if(previewLayout){
    if(!dlg.open||!previewBody.isConnected||pid!==S.project?.id)return;
    const block=plan.blocks.find(row=>row.id==='quantify');
    const issues=plan.blocks.flatMap(row=>row.issues||[]);
    previewBody.innerHTML=readLayoutReview(block?.read_layouts)+(issues.length?banner(issues.join('；'),true):'');
    if(!previewBody.textContent)previewBody.textContent='当前服务未返回逐捕获读段布局。';
    return;
  }
  if(pid!==S.project?.id||S.tool!==action||S.view!=='work')throw Error('预检期间已切换项目或工具，请重新核对后再提交。');
  if(['build_reference','quantify'].includes(action)&&selectionAtPlan!==sourceSelectionRevision)throw Error('参考来源已更改。请核对所选文件后重新执行。');
  if(JSON.stringify(buildSpec())!==JSON.stringify(spec))throw Error('预检期间输入或参数已更改，请核对当前内容后重新执行。');
  if(!plan.ready)throw Error(plan.blocks.flatMap(b=>b.issues).join('；'));
  if(plan.gene_id_map_sha256)spec.params.gene_id_map_sha256=plan.gene_id_map_sha256;
  const r=await api('/api/tool-jobs',spec);
  if(pid!==S.project?.id)return;
  await pollJobs(false);if(pid!==S.project?.id)return;
  if(S.view==='work'&&S.tool===action){render();setDockTab('right','jobs')}
  toast('已提交任务 '+(r.id||r.job?.id||''));
}
async function previewQC(coverage=false){
  validateSpec('preview');const pid=S.project.id,seq=++nextQC;
  const spec=dataSpec('qc',stageLibraries(2));spec.params=visibleToolParams(currentTool());
  const r=await api(coverage?'/api/reference-coverage':'/api/qc-preview',spec);
  if(seq!==nextQC||pid!==S.project?.id)return;S.preview=r.preview||r;render();toast(coverage?'参考覆盖已核对。':'过滤预览已更新。');
}
function valueOfToolField(input){
  const key=input.dataset.param,raw=input.value.trim(),definition=toolFields[key];
  input.setCustomValidity('');
  let value=raw||undefined;
  if(input.dataset.kind==='number'&&raw!=='')value=Number(raw);
  if(input.dataset.kind==='boolean')value=raw==='true';
  if(input.dataset.kind==='array'){
    const values=raw.split(/[,，、;；\s]+/).filter(Boolean).map(Number);
    if(!values.length||values.length>16||values.some(n=>!Number.isFinite(n)||n<=0||n>100))input.setCustomValidity('请输入 1 至 16 个大于 0 且不超过 100 的分辨率。');
    value=[...new Set(values)];
  }
  if(!raw&&definition?.[1]==='number'&&definition[2]!=='')input.setCustomValidity('请填写此项数值。');
  if(['fdr','rho'].includes(key)&&raw!==''&&!(value>0&&value<1))input.setCustomValidity('数值须大于 0 且小于 1。');
  if(!input.checkValidity()){
    input.setAttribute('aria-invalid','true');
    throw Error((definition?.[0]||key)+'：'+input.validationMessage);
  }
  input.removeAttribute('aria-invalid');return value;
}
function visibleToolParams(tool){
  const params={},keys=new Set(toolParameterKeys(tool));
  for(const input of qa('#workSettings [data-param]')){
    const key=input.dataset.param;if(!keys.has(key))continue;
    try{
      const value=valueOfToolField(input);
      if(value!==undefined)params[key]=value;
    }catch(error){input.focus();input.reportValidity();throw error}
  }
  if(tool.action==='leiden'&&params.selected_resolution!==undefined&&!params.resolutions.includes(params.selected_resolution)){
    const el=q('[data-param="selected_resolution"]');el.setCustomValidity('主分辨率须包含在分辨率列表中。');el.focus();el.reportValidity();throw Error(el.validationMessage);
  }
  return params;
}
function setParam(input){
  const key=input.dataset.param;if(!key)return;
  const v=valueOfToolField(input);
  if(auxiliarySourceRoles.includes(key))selectNewReference(key);
  if(v===undefined)delete S.draft.params[key];else S.draft.params[key]=v;
  markChanged();
  if(S.tool==='joint'&&key==='cell_calling'){
    for(const el of qa('[data-joint-impact]'))el.hidden=!jointCanPreviewQC(stageLibraries());
  }
  if(key==='annotation_id'){
    selectNewReference('comparison_gtf');
    render();q('[data-param="annotation_id"]')?.focus({preventScroll:true});
  }
  if(key==='genome_candidate'){
    selectNewReference('fasta');selectNewReference('gtf');
    render();q('[data-param="genome_candidate"]')?.focus({preventScroll:true});
  }
  if(key==='preserve_gene_ids'){
    render();q('[data-param="preserve_gene_ids"]')?.focus({preventScroll:true});
  }
  if(key==='enrichment_source'){
    render();q('[data-param="enrichment_source"]')?.focus({preventScroll:true});
  }
  if(key==='hvg_method'&&q('#hvgSource'))q('#hvgSource').innerHTML=hvgSourceField();
  if([...indexDirectoryRoles,'whitelist','chemistry'].includes(key)&&q('#quantReferenceStatus'))q('#quantReferenceStatus').innerHTML=quantificationReference();
  if(savedAuxFields.includes(key))persistInputs().catch(()=>{});
}
async function init(){
  const req=new URLSearchParams(location.search);
  const navigation=qa('.nav,#selectProject');
  navigation.forEach(button=>button.disabled=true);
  document.querySelectorAll('[data-icon]').forEach(el=>el.outerHTML=icon(el.dataset.icon));
  S.error='';try{
    const b=await api('/api/bootstrap');S.boot=b;S.projects=Array.isArray(b.projects)?b.projects:[];if(!b.references)S.boot.references=[];
    let prev;try{prev=localStorage.getItem('plant-sc-workbench.project')}catch{}
    const requested=req.get('project');
    const chosen=requested?S.projects.find(p=>p.id===requested):
      S.projects.find(p=>p.id===prev)||S.projects.find(p=>p.path===b.demo_project_path)||S.projects[0];
    if(chosen)await activateProject(chosen,false,false);
    else if(requested){
      S.unavailableProject=requested;S.draft=baseState();
      S.error='该链接指向的项目在当前工作区不可用。请从右上角选择已登记的项目，或新建项目。';
    }else restore(null);
    readRoute(req);
    if(S.unavailableProject)S.view='catalog';
    q('#serverDot').classList.add('ready');q('#serverStatus').textContent=b.read_only?'共享演示 · 只读':'本地计算服务已连接';
    if(b.read_only){
      const notice=document.createElement('p');notice.className='share-notice';notice.textContent='只读演示 · 可切换两个公开示例，浏览文件、报告和聚类图。运行自己的数据请使用本地工作台。';
      $main.before(notice);
    }
    if(S.view==='panes')await loadDock();else if(S.view==='files')await loadFiles();else if(S.view==='plots')await loadPlots();else render();
  }catch(err){S.error='连接本地服务失败。'+err.message;q('#serverStatus').textContent='服务连接失败';render()}
  navigation.forEach(button=>button.disabled=false);
  if(!S.boot.read_only)S.pollTimer=setInterval(()=>{if(!document.hidden)pollJobs()},3000);
}
function jobRetry(id){return api('/api/jobs/'+escId(id)+'/cancel',{})}
async function handle(act,el){
  const idx=Number(el.dataset.index);
  switch(act){
    case 'reload-stage-inputs':location.reload();break;
    case 'utility-run':await runUtility();break;
    case 'utility-pick':{const action=S.tool,pid=S.project?.id;await pick('file',path=>{if(S.tool===action&&pid===S.project?.id)setUtilityPath(path)});break}
    case 'utility-folder':go('files');S.scope='project';S.scopeLibrary='';openDir(el.dataset.path);break;
    case 'run-summary':await showScientificSummary(el.dataset.id);break;
    case 'joint-preview':await requireProject(()=>jointRun(true));break;
    case 'joint-low-depth':{
      for(const [key,value] of Object.entries({min_counts:500,min_genes:200})){
        S.draft.params[key]=value;
        const input=q(`[data-param="${key}"]`);if(input)input.value=String(value);
      }
      markChanged();toast('已填入 500 UMI / 200 基因。请先预览过滤影响，再决定是否提交。');break
    }
    case 'joint-qc-preview':await requireProject(jointPreviewQC);break;
    case 'joint-submit':await requireProject(()=>jointRun(false));break;
    case 'view-embedding':openPlots(el.dataset.id,'umap');break;
    case 'view-plots':openPlots(el.dataset.id);break;
    case 'task-io':await showTaskIO(el.dataset.id);break;
    case 'show-projects':showProjects();break;
    case 'new-project':showNewProject();break;
    case 'close':pendingAfterCreate=null;dlg.close();break;
    case 'activate-project':{const p=S.projects.find(v=>v.id===el.dataset.id);dlg.close();if(p)await activateProject(p);break}
    case 'custom-pick':await requireProject(()=>pickStageLocal('file',stageContext('custom_reference')));break;
    case 'project-pick':await pick('directory',path=>{q('#newPath').value=path});break;
    case 'demo':await requireProject(async()=>{const ctx=stageContext(stageRoles[S.step]);const info=await api('/api/discover',{path:S.boot.demo_path});await bindStage(info,ctx)});break;
    case 'add-lib':libDialog();break;
    case 'edit-lib':libDialog(idx);break;
    case 'library-doublets-pick':{
      const field=q('#libDoublets',dlg);
      await pick('file',path=>{if(dlg.open&&field?.isConnected){field.value=path;field.dispatchEvent(new Event('input'));field.focus()}});
      break;
    }
    case 'runs':if(S.view==='work'){setDockTab('right','jobs');focusWorkDock('#tab-jobs')}else go('runs');break;
    case 'focus-stage-files':setDockTab('left','stage');focusWorkDock('#stageFilePanel');break;
    case 'expand-workspace':setWorkExpansion(!dock.expanded);break;
    case 'choose-upstream':setDockTab('left','upstream');focusWorkDock('#tab-upstream');break;
    case 'use-output':await useHandoff(el);break;
    case 'focus-work-settings':setWorkExpansion(false);focusWorkDock('#workSettings');break;
    case 'files':if(S.view==='work'){setDockTab('left','files');focusWorkDock('#tab-files')}else go('files');break;
    case 'qc-preview':await requireProject(previewQC);break;
    case 'quantify-preview':await requireProject(()=>startJob('quantify',true));break;
    case 'reference-coverage':await requireProject(()=>previewQC(true));break;
    case 'compare-gene-ids':await requireProject(compareGeneIDs);break;
    case 'download-gene-comparison':downloadGeneComparison();break;
    case 'open-output':S.scope='project';S.scopeLibrary='';openDir(el.dataset.path);focusWorkDock('#tab-files');break;
    case 'cancel-job':await jobRetry(el.dataset.id);await pollJobs();break;
    case 'refresh-jobs':await pollJobs();break;
    case 'refresh-files':await loadFiles();break;
    case 'open-dir':openDir(el.dataset.path);break;
    case 'open-file':if(isDockView())await openDockFile(el.dataset.path);else await openFile(el.dataset.path);break;
    case 'list':case 'gallery':S.fileMode=act;renderExplorer();break;
    case 'image-prev':stepImage(-1);break;
    case 'image-next':stepImage(1);break;
    case 'zoom-fit':S.zoom=0;applyZoom();break;
    case 'zoom-in':changeZoom(1.35);break;
    case 'zoom-out':changeZoom(1/1.35);break;
    case 'report-generate':break;
    case 'report-select-all':reportState.selected=new Set(successfulReportJobs().map(job=>job.id));reportState.generated=null;renderReport();break;
    case 'report-select-none':reportState.selected.clear();reportState.generated=null;renderReport();break;
    default:if(act.startsWith('stage-')){await stageAction(act,el);break}if(await handleWorkspaceAction(act,el))break;if(act.startsWith('job-'))await requireProject(()=>startJob(act.slice(4)));
  }
}
document.addEventListener('click',async ev=>{
  const link=ev.target.closest('a[data-tool],a[data-flow]');
  if(link){
    if(ev.defaultPrevented||ev.button!==0||ev.ctrlKey||ev.metaKey||ev.shiftKey||ev.altKey)return;
    ev.preventDefault();
    if(S.unavailableProject){toast(S.error,true);q('#selectProject').focus();return}
    if(link.dataset.flow)openFlow(link.dataset.flow);else openTool(link.dataset.tool);
    return;
  }
  const el=ev.target.closest('button');if(!el)return;
  if(el.id==='selectProject'){showProjects();return}
  if(el.id==='menuBtn'){setNavigationOpen(el.getAttribute('aria-expanded')!=='true');return}
  if(el.dataset.view){go(el.dataset.view);return}
  if(el.dataset.tool){openTool(el.dataset.tool);return}
  const act=el.dataset.act;if(!act||el.disabled)return;
  if(demoDisabled(act)){toast('共享演示仅供浏览。计算和文件操作可在本地工作台使用。');return}
  const computation=(['joint-preview','joint-submit','joint-qc-preview','qc-preview','quantify-preview','reference-coverage','compare-gene-ids'].includes(act)||act.startsWith('job-'))?computationKey():null;
  const key=act==='utility-run'?utilityRunKey():computation?computation+'/'+act:act;
  if(busyButtons.has(key)){if(computation)toast('本项目正在处理此操作，请稍候。');return}
  const long=['utility-run','demo','joint-qc-preview','qc-preview','reference-coverage','compare-gene-ids','activate-project','use-output'].includes(act)||act.startsWith('job-');
  if(long){el.disabled=true;el.setAttribute('aria-busy','true');busyButtons.add(key)}
  try {
    await handle(act,el);
    if(computation)displayToolIssue(computation,'');
  }catch(err){
    if(computation)displayToolIssue(computation,err.message);
    toast(err.message,true);
  }
  finally{if(long){
    el.disabled=false;el.removeAttribute('aria-busy');busyButtons.delete(key);
    if(act==='utility-run'&&key===utilityRunKey()&&S.view==='work'&&currentTool()?.utility)renderUtility(currentTool());
    updateExecutionButtons();
  }}
});
document.addEventListener('input',ev=>{
  const el=ev.target;
  if(auxiliarySourceRoles.includes(el.dataset.param))selectNewReference(el.dataset.param);
  if(el.dataset.param){el.setCustomValidity('');el.removeAttribute('aria-invalid');if(['qc','compare_gene_ids'].includes(S.tool))clearQCPreview()}
  if([...indexDirectoryRoles,'whitelist'].includes(el.dataset.param)&&q('#quantReferenceStatus')){
    q('#quantReferenceStatus').innerHTML=quantificationReference({[el.dataset.param]:el.value});
  }
  if(el.id==='customReference'){selectNewReference('custom_reference');S.draft.custom_reference=el.value;markChanged()}
  if(el.id==='fileFilter'){S.fileFilter=el.value;const r=q('#fileRows');if(r&&!S.loadingFiles&&!S.fileError)r.innerHTML=fileRows()}
});
document.addEventListener('change',async ev=>{
  const el=ev.target;try{
    if(el.dataset.param){setParam(el);return}
    if(el.id==='customReference')await persistInputs();
    if(el.id==='referenceSelect'){
      selectNewReference('custom_reference');
      if(S.tool==='quantify')S.draft.quantification_reference=el.value;
      else{
        S.draft.reference=el.value;S.draft.referenceChosen=true;S.draft.referenceNote='';
      }
      markChanged();
      render();const choice=q('#referenceSelect');
      if(choice){const panel=choice.closest('details');if(panel)panel.open=true;choice.focus()}
      await persistInputs();
    }
    if(el.id==='fileSource'){const val=el.value;if(val!=='project')await persistInputs();S.scope=val==='project'?'project':'input';S.scopeLibrary=S.scope==='input'?val.slice(6):'';openDir('')}
  }catch(err){toast(err.message,true)}
});
document.addEventListener('submit',async ev=>{
  const form=ev.target,formId=form.getAttribute('id'); if(!['projectForm','libForm'].includes(formId))return;
  ev.preventDefault();const submit=q('[type="submit"]',form);if(submit.disabled)return;submit.disabled=true;
  try{
    if(formId==='projectForm'){
      const preserve=!S.project, got=await api('/api/projects',{name:q('#newName').value.trim(),path:q('#newPath').value.trim()});const p=got.project||got;
      S.projects=[p,...S.projects.filter(x=>x.id!==p.id)];dlg.close();await activateProject(p,preserve);toast('项目已打开。');
      const after=pendingAfterCreate;pendingAfterCreate=null;if(after)await after();
    }else{
      const idx=Number(form.dataset.index),values=Object.fromEntries(Array.from(new FormData(form),([k,v])=>[k,v.trim()]));
      if(/[\\/]/.test(values.id)||!values.id)throw Error('捕获文库 ID 不能为空或包含路径分隔符。');
      const old=idx>=0?S.draft.libraries[idx]:{};
      const next={...old,...values};
      if(values.path!==old.path)delete next.h5ad_sources;
      const layerIssue=countLayerIssue(next,values.counts_layer);
      if(layerIssue){q('[name="counts_layer"]',form).focus();throw Error(layerIssue)}
      delete next.capture_id_needs_confirmation;
      if(old.upstream_capture&&values.id!==old.upstream_capture)throw Error('来自任务的捕获 ID 已记录在来源回执中。请核对该次任务。');
      if(values.doublet_policy==='remove'&&!values.doublets_tsv){
        const path=q('#libDoublets',form);path.setAttribute('aria-invalid','true');path.focus();
        throw Error('剔除预测双细胞需先选择本捕获的双细胞评分表。');
      }
      if('doublets_tsv' in values&&!values.doublets_tsv){delete next.doublet_policy;delete next.doublets_tsv}
      if(!values.sample&&old.source_manifest&&(old.source_sample_by_barcode||old.sample==='unspecified')){next.sample='unspecified';delete next.sample_is_capture_default}
      else if(values.sample)delete next.sample_is_capture_default;
      else{next.sample=next.id;next.sample_is_capture_default=true}
      if(idx<0){
        addStageLibraries({libraries:[next]},S.step);
      }else{
        next.capture_id=values.id;
        next.id=values.id===captureId(old)?old.id:sourceRowId(values.id,old);
        S.draft.libraries[idx]=next;
        for(const binding of Object.values(S.draft.bindings||{})){
          for(const ids of [binding.ids,...Object.values(binding.toolIds||{})]){
            if(Array.isArray(ids))for(let i=0;i<ids.length;i++)if(ids[i]===old.id)ids[i]=next.id;
          }
        }
      }
      markChanged();await persistInputs();dlg.close();render();
    }
  }catch(err){const out=q(formId==='projectForm'?'#projErr':'#libErr');if(out)out.textContent=err.message;else toast(err.message,true)}
  finally{submit.disabled=false}
});
dlg.addEventListener('cancel',()=>{pendingAfterCreate=null});
document.addEventListener('keydown',ev=>{
  if(!dlg.open||S.modal!=='image'||['INPUT','SELECT','TEXTAREA'].includes(ev.target.tagName))return;
  if(ev.key==='ArrowLeft'){ev.preventDefault();stepImage(-1)}
  if(ev.key==='ArrowRight'){ev.preventDefault();stepImage(1)}
  if(ev.key==='+'||ev.key==='=')changeZoom(1.35);
  if(ev.key==='-')changeZoom(1/1.35);
});
init();

