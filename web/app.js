"use strict";

const glyphs = {
  grid:'<rect x="3" y="3" width="7" height="7" rx="1"/><rect x="14" y="3" width="7" height="7" rx="1"/><rect x="3" y="14" width="7" height="7" rx="1"/><rect x="14" y="14" width="7" height="7" rx="1"/>',
  folder:'<path d="M3 7V5a1 1 0 0 1 1-1h5l2 3h9a1 1 0 0 1 1 1v10a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2z"/>',
  history:'<path d="M3 11a9 9 0 1 1 2 7m-2-6V7m0 5h5m4-5v5l3 2"/>',
  down:'<path d="m7 10 5 5 5-5"/>',right:'<path d="m9 6 6 6-6 6"/>',up:'<path d="m6 14 6-6 6 6"/>',
  layers:'<path d="m3 8 9-5 9 5-9 5zM3 12l9 5 9-5M3 16l9 5 9-5"/>',
  menu:'<path d="M3 5h18M3 12h18M3 19h18"/>',plus:'<path d="M12 5v14M5 12h14"/>',
  folderOpen:'<path d="M3 9V5h7l2 3h8v2M3 10h19l-4 10H3z"/>',
  files:'<path d="M7 3h9l4 4v14H7zM16 3v5h5M4 6v14"/>',
  check:'<path d="m4 12 5 5L20 6"/>',x:'<path d="m6 6 12 12M18 6 6 18"/>',
  sliders:'<path d="M4 5h5m4 0h7M4 12h10m4 0h2M4 19h3m4 0h9"/><circle cx="11" cy="5" r="2"/><circle cx="16" cy="12" r="2"/><circle cx="9" cy="19" r="2"/>',
  leaf:'<path d="M3 19C3 8 11 4 21 3c0 11-6 17-13 17m-5 2L16 9"/>',
  play:'<path d="m8 5 11 7-11 7z"/>',install:'<path d="M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5"/>',
  picture:'<rect x="3" y="3" width="18" height="18" rx="2"/><circle cx="9" cy="9" r="1.5"/><path d="m4 18 5-5 3 3 4-6 5 7"/>',
  table:'<rect x="3" y="4" width="18" height="16" rx="2"/><path d="M3 10h18M9 4v16"/>',
  file:'<path d="M5 3h9l5 5v13H5zM14 3v6h5"/>',
  zoom:'<circle cx="10" cy="10" r="6.5"/><path d="m15 15 6 6M7 10h6m-3-3v6"/>',
  report:'<path d="M5 4h14v16H5zM8 15l3-4 2 2 3-5"/>',
  arrow:'<path d="M4 12h16m-6-6 6 6-6 6"/>',
  info:'<circle cx="12" cy="12" r="9"/><path d="M12 11v6m0-10h.01"/>',
  refresh:'<path d="M20 10a8 8 0 1 0-1 7M20 4v6h-6"/>',
  link:'<path d="m8 16 8-8m-5-1 2-2a5 5 0 0 1 7 7l-2 2m-5 3-2 2a5 5 0 0 1-7-7l2-2"/>',
  compare:'<path d="M4 5h16M4 19h16m-7-14 3 3-3 3m-2 2-3 3 3 3"/>',
  database:'<ellipse cx="12" cy="5" rx="8" ry="3"/><path d="M4 5v14c0 4 16 4 16 0V5M4 12c0 4 16 4 16 0"/>'
};
const icon = k => '<svg aria-hidden="true" class="ico" viewBox="0 0 24 24">'+(glyphs[k]||glyphs.file)+'</svg>';
const e = v => String(v ?? '').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const escId = v => encodeURIComponent(String(v));
const q = (s,root=document)=>root.querySelector(s);
const qa = (s,root=document)=>Array.from(root.querySelectorAll(s));
const nfmt = v => typeof v === 'number' && Number.isFinite(v) ? v.toLocaleString('zh-CN') : String(v ?? '—');
const jobLabels = {queued:'等待运行',running:'正在运行',succeeded:'已完成',failed:'失败',cancelled:'已取消',interrupted:'中断'};
const kindLabels = {matrix:'计数矩阵',filtered:'过滤矩阵',h5ad:'H5AD',raw:'原始液滴',fastq:'FASTQ'};
const baseState = ()=>({libraries:[], reference:'none', custom_reference:'', params:{}});
const S = {view:'catalog',step:2,tool:'qc',boot:{},projects:[],project:null,draft:baseState(),jobs:[],preview:null,files:[],dir:'',scope:'project',scopeLibrary:'',fileFilter:'',fileMode:'list',fileError:'',loadingFiles:false,fileSeq:0,projectSeq:0,error:'',busy:false,modal:'',viewFile:null,zoom:0,pollTimer:null,pickUntil:0};
const $main = q('#content'), dlg=q('#dialog'), modal=q('#dialogBody');
const cacheKey = ()=>'plant-sc-workbench.draft.v2.'+(S.project?.id || 'unsaved');
function save(){ try {sessionStorage.setItem(cacheKey(),JSON.stringify(S.draft))} catch{} }
function restore(defaultSpec){
  let obj=defaultSpec || {};
  try { const t=sessionStorage.getItem(cacheKey()); if(t)obj=JSON.parse(t); } catch{}
  const stored=structuredClone(S.project?.stage_inputs||{}),params={...(obj.params||{})};
  if(stored.aux)for(const key of savedAuxFields)delete params[key];
  obj={...obj,...stored,params:{...params,...(stored.aux||{})}};
  if(stored.libraries&&!('referenceChosen' in stored))delete obj.referenceChosen;
  S.draft={...baseState(),...obj,libraries:Array.isArray(obj.libraries)?obj.libraries:[],params:{...(obj.params||{})}};
  if(typeof S.draft.reference!=='string')S.draft.reference='none';
  if(typeof S.draft.quantification_reference!=='string')S.draft.quantification_reference=selectedReference('quantify');
  S.draft.reference=qcReference(S.draft.reference);
}
function announce(message, urgent=false){
  const channel=q(urgent?'#errorAnnouncement':'#statusAnnouncement');
  channel.replaceChildren(document.createTextNode(String(message)));
}
function toast(msg,bad=false){const el=q('#toast');el.textContent=msg;el.className='toast show'+(bad?' err':'');announce(msg,bad);clearTimeout(toast.timer);toast.timer=setTimeout(()=>el.classList.remove('show'),bad?8500:3800)}
async function api(path,data,signal){
  const opt={method:data===undefined?'GET':'POST',signal,headers:{'Accept':'application/json'}};
  if(data!==undefined){opt.headers['Content-Type']='application/json';opt.body=JSON.stringify(data)}
  const res=await fetch(path,opt);
  let val;try {val=await res.json()}catch{throw Error('服务返回了不可识别的响应（'+res.status+'）。')}
  if(!res.ok || val?.ok===false){const detail=val?.error?.message??val?.error??val?.detail??val?.message;throw Object.assign(Error(typeof detail==='string'?detail:'请求失败（'+res.status+'）。'),{status:res.status})}
  return val;
}
function query(path,obj){const qp=new URLSearchParams();for(const [k,v] of Object.entries(obj))if(v!==undefined&&v!==null&&v!=='')qp.set(k,v);return path+'?'+qp.toString()}
function card(title,ic,body,end='',cls=''){return '<section class="card '+cls+'"><div class="cap"><h2>'+icon(ic)+e(title)+'</h2>'+end+'</div><div class="pad">'+body+'</div></section>'}
function empty(ic,title,description){return '<div class="empty">'+icon(ic)+'<strong>'+e(title)+'</strong>'+e(description)+'</div>'}
function demoDisabled(act){
  return S.boot.read_only&&(/^(utility-run|utility-pick|job-|stage-(upload|pick|directory|path|choose)|custom-pick|project-pick)/.test(act)||
    ['qc-preview','reference-coverage','compare-gene-ids','new-project','add-lib','edit-lib','library-doublets-pick','demo','use-output','mkdir-dialog','copy-entry','reveal-dir','report-generate'].includes(act));
}
function btn(label,act,ic='',style='',attrs=''){if(demoDisabled(act))attrs+=' disabled title="计算和文件操作可在本地工作台使用"';return '<button type="button" class="btn '+style+'" data-act="'+act+'" '+attrs+'>'+(ic?icon(ic):'')+e(label)+'</button>'}
function textBtn(label,act,attrs=''){return '<button type="button" class="text-btn" data-act="'+act+'" '+attrs+'>'+e(label)+'</button>'}
function pill(s,k=''){return '<span class="badge '+e(k)+'">'+e(s)+'</span>'}
function folderPath(v){return String(v||'').replace(/\\/g,'/').split('/').filter(s=>s&&s!=='.').join('/')}
function lastName(v){return folderPath(v).split('/').filter(Boolean).at(-1)||'文件'}
function displayProject(){return S.project?.name || '尚未选择项目'}
function activeJobs(){return S.jobs.filter(j=>['queued','running'].includes(j.state||j.status))}
function projectExportControl(){
  if(!S.project)return '';
  const active=activeJobs();
  if(active.length)return '<span class="hint" role="status">完整项目导出需等待 '+active.length+' 个任务结束：'+e(active.map(j=>j.id).join(', '))+'</span>';
  return '<a class="btn" download href="'+e(query('/api/project-export',{project:S.project.id}))+'">'+icon('install')+'导出完整项目</a>';
}
function summary(rows){return '<dl class="summary">'+rows.map(([k,v])=>'<div><dt>'+e(k)+'</dt><dd>'+e(v)+'</dd></div>').join('')+'</dl>'}
function banner(msg,warn=false){return '<div class="banner'+(warn?' warn':'')+'">'+e(msg)+'</div>'}
function humanSize(v){if(v===undefined || v===null || v==='')return '—';let n=Number(v);if(!Number.isFinite(n))return '—';for(const unit of ['B','KB','MB','GB','TB']){if(Math.abs(n)<1024||unit==='TB')return (n<10&&unit!=='B'?n.toFixed(1):Math.round(n))+' '+unit;n/=1024}}
function dateStr(v){if(v===undefined||v===null||v==='')return '';const d=new Date(typeof v==='number'&&v<1e11?v*1000:v);return Number.isNaN(d.getTime())?String(v):d.toLocaleString('zh-CN',{month:'2-digit',day:'2-digit',hour:'2-digit',minute:'2-digit',hour12:false})}
const displayRef = r=>r?.name||r?.label||r?.id;
function qcReference(id){
  return id==='custom'||(S.boot.references||[]).some(item=>item.id===id)?id:'none';
}
function selectedReference(action=S.tool){
  const id=S.draft.reference||'none';
  if(action!=='quantify')return id;
  if(S.draft.quantification_reference)return S.draft.quantification_reference;
  return refOf(id)?.qc_only?'none':id;
}
function refOf(id=selectedReference()){
  return (S.boot.references||[]).find(v=>v.id===id)||(S.boot.reference_assets?.genome_candidates||[]).find(v=>v.id===id)
}
function param(key,fallback){
  if(key==='groupby'){
    const toolDefault=['pseudobulk','abundance','trajectory','communication'].includes(S.tool)?'cell_type':'leiden';
    return S.draft.params[key]??S.boot.defaults?.[key]??toolDefault;
  }
  return S.draft.params[key]??S.boot.defaults?.[key]??fallback??'';
}
function options(items,sel){return items.map(x=>{const [val,label]=Array.isArray(x)?x:[x,x];return '<option value="'+e(val)+'" '+(String(val)===String(sel)?'selected':'')+'>'+e(label)+'</option>'}).join('')}
function field(label,key,type,def,extras={}){
  const v=param(key,def), help=extras.help?'<span class="hint">'+e(extras.help)+'</span>':'';
  const common='data-param="'+e(key)+'" data-kind="'+type+'" ';
  let ctl;
  if(type==='select')ctl='<select '+common+'>'+options(extras.choices,v)+'</select>';
  else if(type==='boolean')ctl='<select '+common+'>'+options([['true','是'],['false','否']],v)+'</select>';
  else ctl='<input '+common+' type="'+(type==='number'?'number':'text')+'" '+(extras.step?'step="'+extras.step+'" ':'')+(extras.min!==undefined?'min="'+extras.min+'" ':'')+(extras.max!==undefined?'max="'+extras.max+'" ':'')+'value="'+e(Array.isArray(v)?v.join(', '):v)+'" placeholder="'+e(extras.placeholder||'')+'">';
  return '<label class="field '+(extras.full?'full':'')+'"><span>'+e(label)+'</span>'+ctl+help+'</label>';
}
function coreFields(){
  const quant=S.tool==='quantify';
  const ref=selectedReference(),refs=S.boot.references||[];
  const catalog=refs.filter(r=>!['custom','none'].includes(r.id)&&!(quant&&r.qc_only));
  if(quant){
    for(const r of S.boot.reference_assets?.genome_candidates||[]){
      if(!catalog.some(item=>item.id===r.id))catalog.push({...r,name:r.label+' · '+r.assembly});
    }
  }
  const indexes=S.boot.reference_assets?.quantification;
  const list=[['none',quant?'选择已安装组装，或填写自建索引目录':'尚未指定参考'],...catalog.map(r=>{
    const suffix=quant&&Array.isArray(indexes)&&!indexes.some(idx=>idx.reference===r.id&&idx.available)?' · 需提供定量索引':'';
    return [r.id,displayRef(r)+suffix];
  })];
  if(!quant||ref==='custom')list.push(['custom',quant?'项目中已保存的自定义基因集（定量另需索引）':'自定义基因集']);
  let s='<label class="field full"><span>'+(quant?'定量参考组装':'细胞器参考基因集')+'</span><select id="referenceSelect">'+options(list,ref)+'</select></label>';
  if(ref==='custom')s+='<div class="field full"><label for="customReference">自定义参考文件（TSV 或 JSON）</label><div class="inline"><input class="inline-input" id="customReference" value="'+e(S.draft.custom_reference)+'" placeholder="工作台本机文件路径">'+btn('选择本机文件','custom-pick','folder')+btn('上传参考','stage-upload','install','','data-role="custom_reference"')+'</div>'+
    '<small class="hint">TSV 表头为 gene_id 和 compartment，后者填写 mitochondrial 或 plastid。JSON 可用这两个分组名列出基因 ID 数组。</small>'+sourceMessage('custom_reference')+'</div>';
  const assembly=quant?(S.boot.reference_assets?.genome_candidates||[]).find(r=>r.id===ref):null;
  const data=assembly||refOf();if(data){const u=data.source_url||data.source?.url; const url=typeof u==='string'&&/^https?:\/\//i.test(u)?u:'';
    s+='<div class="field full"><span class="hint">'+e([data.species,data.assembly,data.release].filter(Boolean).join(' · '))+(url?'　<a href="'+e(url)+'" target="_blank" rel="noopener noreferrer">参考来源</a>':'')+'</span>'+
      (!quant&&data.id_namespace?'<small class="hint">'+e([data.id_namespace,data.scope_note].filter(Boolean).join(' · '))+'</small>':'')+'</div>'}
  else if(ref==='none')s+='<p class="meta">'+(quant?'根据建库记录选择物种和组装。自建索引可在工具参数中指定。':'选择与物种、组装版本匹配的参考后，可计算细胞器比例。')+'</p>';
  if(quant)for(const note of [data?.id_namespace_note,data?.organelle_scope_note]){
    if(note)s+='<p class="hint">'+e(note)+'</p>';
  }
  if(!quant&&S.draft.referenceNote)s+='<p class="hint">'+e(S.draft.referenceNote)+'</p>';
  return s;
}
function toolHref(action){
  return query('/',{project:S.project?.id||S.unavailableProject,tool:action});
}
function renderNav(){
  const flow=S.view==='work'?workflowFor(S.tool):S.view==='flow'?workflows().find(f=>f.id===S.flow):null;
  q('#workflowNav').innerHTML=workflows().map(row=>{
    const active=flow?.id===row.id;
    const header='<a class="step-link flow-link'+(active?' active':'')+'" data-flow="'+e(row.id)+'" href="'+e(flowHref(row.id))+'"'+
      (active&&S.view==='flow'?' aria-current="page"':'')+'>'+icon(flowGuides[row.id].icon)+e(row.title)+'</a>';
    if(!active)return header;
    const children=toolsForFlow(row).map(t=>{
      const selected=S.view==='work'&&S.tool===t.action;
      return '<a class="step-link'+(selected?' active':'')+'" href="'+e(toolHref(t.action))+'" data-tool="'+e(t.action)+'"'+
        (selected?' aria-current="page"':'')+'>'+e(t.title)+'</a>';
    });
    return header+'<div class="flow-tools">'+children.join('')+'</div>';
  }).join('');
  qa('.nav').forEach(b=>{b.classList.toggle('active',b.dataset.view===S.view);if(b.dataset.view===S.view)b.setAttribute('aria-current','page');else b.removeAttribute('aria-current')});
  q('#crumbParent').innerHTML=S.view==='work'&&flow?'<a href="'+e(flowHref(flow.id))+'" data-flow="'+e(flow.id)+'">'+e(flow.title)+'</a><span class="slash"> / </span>':'';
  q('#crumb').textContent=({catalog:'流程总览',flow:flow?.title,work:currentTool()?.title||'分析工具',panes:'分区工作区',files:'文件管理器',plots:'结果可视化',report:'科研报告',runs:'任务与接口'})[S.view];
  q('#projectName').textContent=S.project?.name||'选择或新建项目';
  $main.setAttribute('aria-label',q('#crumb').textContent);
  document.title=q('#crumb').textContent+' · 植物单细胞工作台';
  syncAssistant();
}
function hero(title,description,actions=''){return '<div class="hero"><div><h1>'+e(title)+'</h1><p class="sub">'+e(description)+'</p></div><div class="top-actions">'+actions+'</div></div>'}
function lastJobHTML(){
  if(!S.project)return empty('history','还没有运行记录','创建项目后，可在此查看任务进度。');
  const latest=S.jobs.find(stageMatchesJob);
  return latest?jobHTML(latest,true):empty('history','本步尚未运行','提交后可在此查看任务进度。');
}
function renderWork(){
  const tool=currentTool();
  if(!tool){S.view='catalog';render();return}
  if(tool.utility){renderUtility(tool);return}
  const project=S.project?.id||'';
  let layout=q('#workLayout');
  if(!layout||layout.dataset.project!==project){
    $main.innerHTML='<div id="workHero"></div><div id="workLayout" class="work-layout"><div id="workSettings" class="stack" tabindex="-1"></div>'+
      '<section id="workDock" aria-label="步骤内项目工作区"><div class="work-dock-head"><h2>'+icon('layers')+'项目工作区</h2>'+
      '<div class="inline">'+btn('分析设置','focus-work-settings','','mobile-stage-files')+btn('展开工作区','expand-workspace','zoom')+'</div></div><div id="workDockBody"></div></section></div>';
    layout=q('#workLayout');layout.dataset.project=project;
  }
  const changed=layout.dataset.tool!==S.tool;
  layout.dataset.tool=S.tool;
  layout.dataset.step=S.step;
  q('#workHero').innerHTML=hero(tool.title,tool.engine,btn('本步文件','focus-stage-files','','mobile-stage-files')+btn('新建项目','new-project','plus'))+(S.error?banner(S.error,true):'')+'<div id="stageSaveNotice" role="status" class="banner" hidden></div>';
  q('#workSettings').innerHTML=toolInterface(tool)+toolInput(tool)+toolSettings(tool)+
    '<div id="computationIssue" class="banner warn" hidden></div>';
  updateInputSaveNotice();
  displayToolIssue(computationKey(),toolIssues.get(computationKey()));
  const fresh=mountDock(q('#workDockBody'));
  if(!fresh)q('#dock-stage').innerHTML=stageFilesPanel();
  setWorkExpansion(dock.expanded);
  if(fresh)loadFiles();
  if(fresh||changed){
    if(changed&&!visual.pinned){
      const candidate=outputJobs()[0];
      visual.job=candidate?.id||'';visual.plot=S.step===2?'qc':S.step===4?'umap':'';
    }
    loadPlots();
  }else renderExplorer();
  const previewAction=q('#dock-preview [data-preview-input]');
  if(previewAction&&dock.preview)previewAction.innerHTML=fileHandoffAction(dock.preview.path,dock.preview.scope);
  if(dock.left==='upstream')renderHandoffs();
  refreshStageFiles();
  if(['qc','joint'].includes(S.tool)&&S.preview)chartPreview().catch(err=>toast(err.message,true));
}
function render(){
  renderNav();if(S.view==='catalog')renderCatalog();else if(S.view==='flow')renderFlow();else if(S.view==='work')renderWork();else if(S.view==='panes')renderDock();else if(S.view==='files')renderExplorer();else if(S.view==='plots')renderPlots();else if(S.view==='report')renderReport();else renderRuns();
}
function go(view){
  if(S.view!==view)leaveSourceView();
  S.view=view; setNavigationOpen(false);
  syncRoute();
  if(view==='panes')loadDock();else if(view==='files')loadFiles();else if(view==='plots')loadPlots();else{render();if(view==='runs')pollJobs()}
  window.scrollTo({top:0,behavior:'instant'});
  $main.focus({preventScroll:true});
}

const compactNavigation=window.matchMedia('(max-width: 700px)');
function setNavigationOpen(requested, returnToButton=false){
  const rail=q('#rail'),button=q('#menuBtn'),open=compactNavigation.matches&&requested;
  if(!open&&compactNavigation.matches&&rail.contains(document.activeElement))returnToButton=true;
  rail.classList.toggle('open',open);
  rail.inert=compactNavigation.matches&&!open;
  button.setAttribute('aria-expanded',String(open));
  if(open)(rail.querySelector('[aria-current="page"]')||rail.querySelector('button'))?.focus();
  else if(returnToButton&&compactNavigation.matches)button.focus();
}
compactNavigation.addEventListener('change',()=>setNavigationOpen(false));
setNavigationOpen(false);
document.addEventListener('keydown',ev=>{
  if(ev.key==='Escape'&&!dlg.open&&q('#rail').classList.contains('open')){
    ev.preventDefault();setNavigationOpen(false,true);
  }
});
function dismissNavigationOutside(ev){
  if(q('#rail').classList.contains('open')&&!ev.target.closest('#rail,#menuBtn'))setNavigationOpen(false);
}
document.addEventListener('pointerdown',dismissNavigationOutside);
document.addEventListener('focusin',dismissNavigationOutside);
q('.skip').addEventListener('click',ev=>{
  if(ev.ctrlKey||ev.metaKey||ev.shiftKey||ev.altKey)return;
  ev.preventDefault();setNavigationOpen(false);$main.focus();
});

