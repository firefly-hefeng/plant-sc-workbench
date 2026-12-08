let stageRequest=0;
function stageMatchesJob(j){return S.tool==='joint'?['analysis','quality','from_qc'].includes(j.action):j.action===S.tool}
function outputJobs(){return S.jobs.filter(j=>j.state==='succeeded'&&stageMatchesJob(j))}
function stageInputsHTML(){
  const row=(label,detail,key)=>'<div class="context-file">'+icon('file')+'<div>'+(key?'<button class="text-btn" data-input-folder="'+e(key)+'" title="在文件分区查看">'+e(label)+'</button>':'<strong>'+e(label)+'</strong>')+'<small title="'+e(detail)+'">'+e(detail)+'</small></div></div>';
  let rows=[];
  if(S.tool==='joint'&&jointDraft().source==='checkpoint'){
    const parent=jointDraft().parent;
    return parent?row('qc.h5ad','来源质控任务 '+parent):'<p class="hint">选择本项目的质控检查点。</p>';
  }
  if(stageRoles[S.step]&&!standalone.includes(S.tool)&&S.tool!=='build_reference')rows=stageLibraries().map(l=>{
    if(['joint','qc','merge','ambient'].includes(S.tool)){
      const raw=l.kind==='raw'?l.path:l.raw_path,candidates=l.kind==='raw'?l.filtered_path:l.path;
      if(raw&&candidates){
        const capture=captureId(l)+' · ';
        return row(capture+'原始液滴矩阵',raw,raw===l.path?l.id:null)+
          row(capture+'候选条码矩阵',candidates,candidates===l.path?l.id:null);
      }
    }
    const members=l.input_files||[];
    const layer=countLayerText(l)?' · 原始计数 '+countLayerText(l):'';
    if(!members.length)return row(lastName(l.path),captureId(l)+' · '+l.path+layer,l.id);
    return row(captureId(l)+' · '+(kindLabels[l.kind]||'文库'),members.slice(0,3).join(' · ')+(members.length>3?' 等 '+members.length+' 个文件':''),l.id);
  });
  if(standalone.includes(S.tool)){
    const src=moduleInput();
    if(src.mode==='file'&&src.file)rows.push(row(lastName(src.file),src.file,objectKey(S.step,activeModule())));
    if(src.mode==='parent'){
      const parent=q('#componentParent')?.value;
      if(parent){
        const job=S.jobs.find(j=>j.id===parent);
        const filename=job?objectFilename(job):'component.h5ad';
        const dir='runs/'+parent+'/results';
        rows.push('<div class="context-file">'+icon('file')+'<div><button class="text-btn" data-stage-folder="'+e(dir)+'" data-job="'+e(parent)+'">'+e(filename)+'</button><small>'+e((jobNames[job?.action]||'上游任务')+' · '+parent)+'</small></div></div>');
      }
    }
  }
  if(S.tool==='build_reference'){
    const source=S.boot.reference_assets?.genome_candidates?.find(r=>r.id===param('genome_candidate',''));
    if(source)rows.push(row(source.label,source.assembly+' · '+source.release+' · FASTA / GTF'));
  }
  if(S.step===1)for(const key of toolParameterKeys(currentTool()).filter(k=>['fasta','gtf','star_index','whitelist','gene_id_map'].includes(k))){
    const path=S.draft.params[key];if(path)rows.push(row(lastName(path),path));
  }
  if(S.step===2)for(const lib of stageLibraries()){
    const keys=S.tool==='ambient'?['filtered_path','raw_path','clusters_tsv']:S.tool==='merge'?['qc_tsv','doublets_tsv','corrected_path']:[];
    for(const key of keys)if(lib[key]){
      const use=key==='doublets_tsv'?' · '+(lib.doublet_policy==='remove'?'剔除预测双细胞':'仅报告双细胞'):'';
      rows.push(row(captureId(lib)+' · '+lastName(lib[key])+use,lib[key]));
    }
  }
  if(S.draft.reference==='custom'&&S.draft.custom_reference&&stageRoles[S.step])rows.push(row(lastName(S.draft.custom_reference),S.draft.custom_reference));
  return rows.join('')||'<p class="hint">选择输入后在此显示。</p>';
}
function renderStageInputsRail(){const el=q('#stageInputList');if(el)el.innerHTML=stageInputsHTML()}
function stageFilesPanel(){
  return '<aside id="stageFilePanel" tabindex="-1" class="aside stage-rail">'+card('本步文件','files','<h3 class="context-label">当前输入</h3><div id="stageInputList"></div><div class="rule"></div><h3 class="context-label">已生成的结果</h3><div id="stageJobPicker"></div><div id="stageOutputList"></div>')+
    card('本步最近任务','history','<div id="lastJob">'+lastJobHTML()+'</div>',textBtn('全部','runs'))+'</aside>';
}
function refreshStageJobs(){
  if(S.view!=='work')return;
  if(S.tool==='joint')refreshJointParents();
  renderStageInputsRail();refreshStageFiles();
  const mode=q('#stageMode'),select=q('#componentParent');
  if(mode){
    const jobs=moduleParents(activeModule());
    if(mode.value==='parent'&&!jobs.length){render();return}
    mode.innerHTML=inputModes(jobs,mode.value);
  }
  if(select&&document.activeElement!==select){
    const value=select.value,actions=moduleParents(activeModule());
    select.innerHTML=parentChoices(actions,value);
  }
}
async function refreshStageFiles(){
  const pid=S.project?.id,step=S.step;
  const list=q('#stageOutputList'),picker=q('#stageJobPicker');
  if(!list||!picker)return;
  renderStageInputsRail();
  const jobs=outputJobs(),selected=stageBinding().output,job=jobs.find(j=>j.id===selected)||jobs[0];
  if(!job){++stageRequest;delete list.dataset.source;list.innerHTML='<p class="hint">此工作位尚无已完成的结果。</p>';picker.innerHTML='';return}
  picker.innerHTML='<select aria-label="本步结果来源" id="stageOutputJob" class="inline-input">'+options(jobs.map(j=>[j.id,jobSourceLabel(j)]),job.id)+'</select>';
  if(list.dataset.source===job.id)return;
  const seq=++stageRequest;list.dataset.source=job.id;
  list.innerHTML='<p class="hint">读取结果文件…</p>';
  try{
    const data=await api(query('/api/stage-files',{project:pid,job:job.id,step}));
    if(!list.isConnected||seq!==stageRequest||pid!==S.project?.id)return;
    const renderRow=f=>'<div class="stage-result-row"><button type="button" class="context-result" data-stage-artifact="'+e(f.path)+'" data-kind="'+e(f.type)+'" title="'+e(f.path)+'">'+icon(f.type==='dir'?'folder':entryType(f)==='image'?'picture':entryType(f)==='table'?'table':'file')+'<span>'+e(f.name)+(f.selectors?.length?'<small>'+e(f.selectors.join(' · '))+'</small>':'')+'</span>'+icon('right')+'</button>'+fileHandoffAction(f.path,'project')+'</div>';
    list.innerHTML=(data.items.length?data.items.slice(0,6).map(renderRow).join(''):'<p class="hint">从来源目录查看该任务的归档文件。</p>')+
      (data.items.length>6?'<details class="accordion"><summary>其余 '+(data.items.length-6)+' 项</summary>'+data.items.slice(6).map(renderRow).join('')+'</details>':'')+
      '<button type="button" class="text-btn" data-stage-folder="'+e(data.directory)+'" data-job="'+e(job.id)+'">'+icon('folderOpen')+' 在分区查看此目录</button>';
  }catch(err){if(list.isConnected&&seq===stageRequest){delete list.dataset.source;list.innerHTML=banner(err.message,true)}}
}
function openStageFolder(path,job){
  S.scope='project';S.scopeLibrary='';openDir(path);
  if(job)openPlots(job);
  focusWorkDock('#tab-files');
}
document.addEventListener('click',ev=>{
  const button=ev.target.closest('button');if(!button)return;
  if(button.dataset.inputFolder){
    S.scope='input';S.scopeLibrary=button.dataset.inputFolder;openDir('');focusWorkDock('#tab-files');
  }else if(button.dataset.stageArtifact){
    if(button.dataset.kind==='dir'){openStageFolder(button.dataset.stageArtifact,q('#stageOutputJob').value);return}
    openDockFile(button.dataset.stageArtifact,'project','');focusWorkDock('#tab-preview');
  }else if(button.dataset.stageFolder)openStageFolder(button.dataset.stageFolder,button.dataset.job);
});
document.addEventListener('change',ev=>{
  if(ev.target.id==='stageOutputJob'){stageBinding().output=ev.target.value;persistInputs().catch(()=>{});refreshStageFiles()}
});

