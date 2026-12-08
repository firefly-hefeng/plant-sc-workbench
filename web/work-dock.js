/* Connect the existing file, preview, plot and job panels to the active scientific step. */
function setWorkExpansion(expanded){
  const layout=q('#workLayout');if(!layout)return;
  dock.expanded=expanded;layout.dataset.expanded=String(expanded);
  const button=q('[data-act="expand-workspace"]',layout);
  button.innerHTML=icon(expanded?'layers':'zoom')+(expanded?'返回分析设置':'展开工作区');
  button.setAttribute('aria-expanded',String(expanded));
  requestAnimationFrame(resizeDockPlot);
}
function focusWorkDock(selector){
  if(S.view!=='work')return;
  const control=q(selector);if(!control)return;
  control.focus({preventScroll:true});control.scrollIntoView({block:'nearest',inline:'nearest'});
}
function handoffTarget(){
  if(S.tool==='quantify'||(S.tool==='joint'&&jointDraft().source==='fastq'))return 'index';
  if(S.tool==='merge')return 'decisions';
  if(['call','ambient'].includes(S.tool))return 'raw';
  if(S.tool==='qc')return 'counts';
  return standalone.includes(S.tool)?S.tool:null;
}
const handoffUses={index:'定量参考索引',counts:'候选条码计数',raw:'原始液滴',decisions:'整数计数和逐条码质控表',...jobNames};
const captureTargets=['raw','counts','decisions'];
function eligibleJobs(target){
  if(target==='decisions')return S.jobs.filter(j=>j.state==='succeeded'&&j.action==='qc');
  if(['raw','counts'].includes(target))return S.jobs.filter(j=>j.state==='succeeded'&&(['call','quantify'].includes(j.action)||j.has_reads));
  if(target==='index')return S.jobs.filter(j=>j.action==='build_reference'&&j.state==='succeeded');
  return target?moduleParents(target):[];
}
function objectFilename(job){
  return job.action==='quality'?'qc.h5ad':(standalone.includes(job.action)||job.action==='merge')?'component.h5ad':'analysis.h5ad';
}
function sourceArchive(project,job,name){
  return api(query('/api/file',{project,path:'runs/'+job+'/'+name}));
}
const archiveCache=new Map();
async function readHandoffArchive(project,job){
  const [io,request]=await Promise.all([api(query('/api/task-io',{project,job})),sourceArchive(project,job,'request.json')]);
  let modules=io.modules.filter(m=>['reference','quantify','call','qc'].includes(m.module));
  if(!modules.length){
    const receipt=await sourceArchive(project,job,'results/receipt.json');
    modules=(receipt.upstream||[]).map(r=>({module:r.component,capture:r.capture,outputs:{
      raw:r.raw_path?[{path:r.raw_path}]:[],counts:r.filtered_path?[{path:r.filtered_path}]:[],
      index:r.reference_dir?[{path:r.reference_dir}]:[]}}));
  }
  const artifacts=[];
  for(const m of modules){
    if(m.module==='reference'&&m.outputs.index?.[0]?.path){
      artifacts.push({target:'index',path:m.outputs.index[0].path,engine:request.params.quantifier||'starsolo'});
    }else if(m.capture){
      const original=request.libraries.find(l=>l.id===m.capture)||{};
      const lib={...original,id:m.capture,sample:original.sample||m.capture,upstream_capture:m.capture,upstream_job:job};
      const raw=m.outputs.raw?.[0]?.path||m.inputs?.raw?.[0]?.path;
      const counts=m.outputs.counts?.[0]?.path;
      const metrics=m.outputs.metrics?.find(artifact=>artifact.path?.endsWith('qc.tsv'))?.path;
      const matrix=m.inputs?.counts?.[0]?.path;
      if(raw)artifacts.push({target:'raw',path:raw,capture:m.capture,lib:{...lib,kind:'raw',path:raw,filtered_path:counts||''}});
      if(counts)artifacts.push({target:'counts',path:counts,capture:m.capture,lib:{...lib,kind:'matrix',path:counts,raw_path:raw||''}});
      if(metrics&&matrix)artifacts.push({target:'decisions',path:metrics,capture:m.capture,lib:{...lib,kind:'matrix',path:matrix,qc_tsv:metrics}});
    }
  }
  return {artifacts,reference:request.reference?.id};
}
function getHandoffArchive(project,job){
  const key=project+'/'+job;
  if(!archiveCache.has(key)){
    const value={};
    value.pending=readHandoffArchive(project,job).then(data=>{value.data=data;return data}).catch(err=>{archiveCache.delete(key);throw err});
    archiveCache.set(key,value);
  }
  return archiveCache.get(key).pending;
}
function usableArtifact(a,target){
  return a.target===target&&(target!=='index'||a.engine==='starsolo');
}
function useButton(job,target,capture='',label='用作本步输入'){
  const bound=captureTargets.includes(target)?stageLibraries().some(l=>l.upstream_job===job&&l.upstream_capture===capture):
    target!=='index'&&moduleInput().mode==='parent'&&moduleInput().parent===job;
  return btn(bound?'已选作输入':label,'use-output','link','handoff-btn','data-source-job="'+e(job)+'" data-target="'+e(target)+'" data-capture="'+e(capture)+'"');
}
function fileHandoffAction(path,scope){
  if(S.view!=='work'||scope!=='project'||!S.project)return '';
  const match=/^runs\/([^/]+)\//.exec(path);if(!match)return '';
  const job=S.jobs.find(j=>j.id===match[1]&&j.state==='succeeded');if(!job)return '';
  const target=handoffTarget();
  if(!target)return '';
  if(target!=='index'&&!captureTargets.includes(target)){
    if(path!==job.output+'/'+objectFilename(job)||!moduleParents(target).some(j=>j.id===job.id))return '';
    return useButton(job.id,target);
  }
  const data=archiveCache.get(S.project.id+'/'+job.id)?.data;if(!data)return '';
  const absolute=folderPath(S.project.path+'/'+path);
  const item=data.artifacts.find(a=>usableArtifact(a,target)&&[a.path,a.lib?.filtered_path].some(p=>p&&folderPath(p)===absolute));
  return item?useButton(job.id,target,item.capture):'';
}
function warmDirectoryHandoffs(){
  if(S.view!=='work'||S.scope!=='project'||!S.project||!['index',...captureTargets].includes(handoffTarget()))return;
  const parent=/^runs\/([^/]+)(?:\/|$)/.exec(S.dir)?.[1];
  if(!parent||!eligibleJobs(handoffTarget()).some(j=>j.id===parent))return;
  const pid=S.project.id,dir=S.dir;
  if(archiveCache.get(pid+'/'+parent)?.data)return;
  getHandoffArchive(pid,parent).then(()=>{
    if(S.project?.id===pid&&S.scope==='project'&&S.dir===dir&&S.view==='work'){renderExplorer();if(dock.left==='preview')drawDockPreview()}
  }).catch(()=>{});
}
let handoffRequest=0;
const pickedHandoffs=new Map();
async function renderHandoffs(retry=false){
  const el=q('#dock-upstream');if(!el||dock.left!=='upstream')return;
  const seq=++handoffRequest,pid=S.project?.id,step=S.step,target=handoffTarget();
  const jobs=eligibleJobs(target),key=[pid,step,target].join('/');
  if(el.dataset.sourceKey!==key){
    el.dataset.sourceKey=key;
    el.innerHTML='<div class="handoff-panel"><div class="fields"><h3 class="context-label">'+e(handoffUses[target])+'</h3><label class="field" hidden>上游任务<select id="handoffSource"></select></label></div><div id="handoffItems" aria-live="polite"></div></div>';
  }
  const picker=q('#handoffSource',el);
  const preferred=pickedHandoffs.get(key)||picker.value;
  const chosen=jobs.find(j=>j.id===preferred)||jobs[0];
  const choices=options(jobs.map(j=>[j.id,jobSourceLabel(j)]));
  if(picker.optionMarkup!==choices){picker.optionMarkup=choices;picker.innerHTML=choices}
  if(chosen&&picker.value!==chosen.id)picker.value=chosen.id;
  picker.closest('label').hidden=!chosen;
  const host=q('#handoffItems',el);
  const previous=host.dataset.job;
  host.dataset.job=chosen?.id||'';
  function show(html){
    if(host.resultMarkup===html)return;
    const retryFocused=document.activeElement?.matches('[data-handoff-retry]')&&host.contains(document.activeElement);
    host.resultMarkup=html;host.innerHTML=html;
    if(retryFocused)(q('button',host)||picker).focus({preventScroll:true});
  }
  if(!chosen){host.removeAttribute('aria-busy');show(empty('link','暂无兼容的上游结果','可从本工具的输入区选择文件。'));return}
  const active=()=>seq===handoffRequest&&host.isConnected&&pid===S.project?.id&&S.step===step&&dock.left==='upstream'&&target===handoffTarget();
  function item(name,detail,capture=''){
    return '<div class="handoff-row">'+icon('file')+'<div><strong>'+e(name)+'</strong><small>'+e(detail)+'</small></div>'+useButton(chosen.id,target,capture)+'</div>';
  }
  const browse=btn('查看来源目录','open-output','folder','','data-path="'+e(chosen.output)+'"');
  if(target!=='index'&&!captureTargets.includes(target)){
    show(item(objectFilename(chosen),jobNames[chosen.action]+' → '+handoffUses[target])+browse);return;
  }
  const retryButton=q('[data-handoff-retry]',host);
  if(previous===chosen.id&&retryButton&&!retry&&host.getAttribute('aria-busy')!=='true')return;
  host.setAttribute('aria-busy','true');
  if(previous!==chosen.id)show('<p class="hint">正在读取归档输出…</p>');
  try{
    const data=await getHandoffArchive(pid,chosen.id);if(!active())return;
    const available=data.artifacts.filter(a=>usableArtifact(a,target));
    show((available.length?available.map(a=>item(a.capture||lastName(a.path),a.target==='index'?a.engine+' · '+a.path:
      handoffUses[a.target]+' · '+a.path,a.capture)).join(''):banner('此任务没有与当前用途和引擎匹配的产物。'))+browse);
  }catch(err){
    if(active())show(banner(err.message,true)+'<button type="button" class="btn" data-handoff-retry>重新读取归档</button>');
  }finally{if(active())host.removeAttribute('aria-busy')}
}
async function useHandoff(el){
  if(S.view!=='work'||!S.project)return;
  const step=S.step,pid=S.project.id,target=el.dataset.target,job=el.dataset.sourceJob;
  if(target!==handoffTarget()||!eligibleJobs(target).some(j=>j.id===job))throw Error('所选产物与当前工作位或模块不匹配。');
  if(captureTargets.includes(target)){await reuseCapture(job,target,el.dataset.capture);return}
  if(target==='index'){
    const context=stageContext('star_index');
    beginSourceCheck(context,'正在读取上游任务的索引目录。');
    try{
      const data=await getHandoffArchive(pid,job);
      if(!currentSource(context))return;
      const index=data.artifacts.find(a=>usableArtifact(a,target));
      if(!index)throw Error('所选索引与定量引擎不匹配。');
      await bindStage({path:index.path},context);
    }catch(error){
      if(currentSource(context))throw error;
    }finally{finishSourceCheck(context)}
    return;
  }
  const input=moduleInput();input.mode='parent';input.parent=job;
  markChanged();await persistInputs();
  if(pid===S.project?.id&&step===S.step){render();toast('已选为'+handoffUses[target]+'的输入 · '+job.slice(0,8))}
}
document.addEventListener('change',ev=>{
  const el=ev.target;
  if(el.id==='handoffSource'){
    pickedHandoffs.set([S.project?.id,S.step,handoffTarget()].join('/'),el.value);renderHandoffs();
  }
});
document.addEventListener('click',ev=>{
  const retry=ev.target.closest('[data-handoff-retry]');
  if(retry&&retry.closest('#handoffItems')?.getAttribute('aria-busy')!=='true')renderHandoffs(true);
});

