const stageRoles={1:'reads',2:'counts'};
const inputHelp={
  reads:'成对的 .fastq.gz 或 .fq.gz 测序文件。可识别 10x、样本名_R1/R2 和公开读段号_1/2 命名',
  counts:'10x MEX 目录、GEX H5 或整数计数 H5AD',
  libraries:'成对 FASTQ、计数矩阵或 TSV/CSV 样本表（id、path 两列必填）',
  object:'带有所选模块必需字段的 H5AD'
};
const fileFormats={reads:'.gz',counts:'.h5ad,.h5,.mtx,.gz,.tsv,.csv,.json',libraries:'.h5ad,.h5,.mtx,.gz,.tsv,.csv,.json',object:'.h5ad',fasta:'.fa,.fna,.fas,.fasta,.fa.gz,.fna.gz,.fas.gz,.fasta.gz',gtf:'.gtf,.gtf.gz',custom_reference:'.json,.tsv',gene_id_map:'.json',whitelist:'.txt,.tsv,.gz',clusters_tsv:'.tsv',annotation_map:'.tsv,.csv',gene_sets:'.gmt',lr_pairs:'.tsv,.csv'};
let inputSaves=Promise.resolve();
const projectInputStates=new WeakMap();
fileFormats.comparison_gtf=fileFormats.gtf;
const savedAuxFields=['fasta','gtf','whitelist','gene_id_map','clusters_tsv','star_index','reference_dir','quantifier','genome_candidate','preserve_gene_ids','annotation_id','comparison_gtf','graph_representation','graph_n_pcs','annotation_map','gene_sets','lr_pairs'];
const indexDirectoryRoles=['star_index'];
const auxiliarySourceRoles=['fasta','gtf','comparison_gtf','whitelist','gene_id_map','annotation_map','gene_sets','lr_pairs',...indexDirectoryRoles];
const librarySearches=new Map(),sourceMessages=new Map();
const pendingSources=new Map();
let sourceViewRevision=0;
let sourceSelectionRevision=0;
function leaveSourceView(){
  ++sourceViewRevision;
  ++sourceSelectionRevision;
  pendingSources.clear();
}
function pendingSource(role){
  for(const item of pendingSources.values()){
    if((!role||item.role===role)&&item.projectSeq===S.projectSeq&&item.project===S.project?.id&&item.tool===S.tool)return item;
  }
  return null;
}
function updateExecutionButtons(){
  if(S.view!=='work')return;
  const state=S.project&&projectInputStates.get(S.project);
  const busySource=!!pendingSource(),saving=!!state?.last;
  for(const button of qa('#workSettings [data-act^="job-"],#workSettings [data-act^="joint-"],#workSettings [data-act="qc-preview"],#workSettings [data-act="reference-coverage"],#workSettings [data-act="compare-gene-ids"],[data-act="utility-run"]')){
    const action=button.dataset.act;
    const busyKey=action==='utility-run'?utilityRunKey():computationKey()+'/'+action;
    const missingEngine=['job-build_reference','job-quantify'].includes(action)&&S.boot.tools?.starsolo?.available===false;
    const jointBlocked=action.startsWith('joint-')&&(jointBusy||(action==='joint-submit'&&!jointReview?.plan.ready));
    button.disabled=S.boot.read_only||jointBlocked||missingEngine||busyButtons.has(busyKey)||busySource||saving||!!state?.error;
    button.toggleAttribute('data-input-saving',saving);
    if(saving)button.setAttribute('aria-describedby','stageSaveNotice');
    else if(button.getAttribute('aria-describedby')==='stageSaveNotice')button.removeAttribute('aria-describedby');
  }
}
function refreshSourceCheck(role){
  if(S.view!=='work')return;
  const region=q('[data-stage-source-error="'+CSS.escape(role)+'"]');
  if(region){
    const text=pendingSource(role)?.message||sourceMessages.get(inputViewKey(role))||'';
    region.textContent=text;region.hidden=!text;
  }
  updateExecutionButtons();
}
function beginSourceCheck(ctx,message){
  if(!['object','custom_reference',...auxiliarySourceRoles].includes(ctx.role)&&
      !(ctx.tool==='joint'&&['reads','counts'].includes(ctx.role)))return;
  if(ctx.tool==='joint')invalidateJointReview();
  if(!ctx.tracked)++sourceSelectionRevision;
  if(ctx.role==='comparison_gtf')clearQCPreview();
  const previous=sourceMessages.get(inputViewKey(ctx.role)),alert=q('#errorAnnouncement');
  if(previous&&alert?.textContent===previous)alert.replaceChildren();
  ctx.tracked=true;ctx.message=message;
  pendingSources.set(ctx.role,ctx);refreshSourceCheck(ctx.role);announce(ctx.message);
}
function currentSource(ctx){
  if(S.project?.id!==ctx.project||S.tool!==ctx.tool||S.view!=='work'||ctx.projectSeq!==S.projectSeq||ctx.viewRevision!==sourceViewRevision)return false;
  return !ctx.tracked||pendingSource(ctx.role)===ctx;
}
function finishSourceCheck(ctx){
  if(!ctx?.tracked||pendingSources.get(ctx.role)!==ctx)return;
  pendingSources.delete(ctx.role);
  if(ctx.project===S.project?.id&&ctx.tool===S.tool)refreshSourceCheck(ctx.role);
}
function selectNewReference(role){
  ++sourceSelectionRevision;
  const pending=pendingSource(role);
  sourceMessages.delete(inputViewKey(role));
  if(pending)finishSourceCheck(pending);
  else refreshSourceCheck(role);
}
function bindingError(ctx,error){
  const path=ctx.role==='object'?moduleInput().file:
    ctx.role==='custom_reference'?S.draft.custom_reference:auxiliarySourceRoles.includes(ctx.role)?param(ctx.role,''):'';
  return path?error.message.replace(/[。.]$/,'')+'。当前仍绑定 '+path:error.message;
}
const libraryDesignLabels={sample:'样本',batch:'批次',condition:'处理条件',organ:'器官',species:'物种',modality:'实验类型',reference_id:'参考',counts_layer:'计数层'};
function inputViewKey(role=''){return JSON.stringify([S.project?.id||'',S.tool,role])}
function sourceMessage(role){
  let issue=sourceMessages.get(inputViewKey(role));
  const pending=pendingSource(role);
  if(pending)issue=pending.message;
  let contents='';
  if(Array.isArray(issue)){
    const groups=new Map();
    for(const {id,key,incoming} of issue){
      const index=S.draft.libraries.findIndex(l=>l.id===id),lib=S.draft.libraries[index];
      if(!lib||lib[key]===incoming)continue;
      if(!groups.has(id))groups.set(id,{index,rows:[]});
      groups.get(id).rows.push('<tr><th scope="row">'+e(libraryDesignLabels[key])+'</th><td>'+e(lib[key]||'空')+'</td><td>'+e(incoming)+'</td></tr>');
    }
    if(groups.size)contents='<strong>'+groups.size+' 个文库的来源信息与已登记值不同</strong>'+
      '<details '+(groups.size===1?'open':'')+'><summary>核对登记差异</summary><div class="stage-source-comparison">'+
      [...groups.values()].map(group=>{const capture=captureId(S.draft.libraries[group.index]);return '<div class="stage-source-heading"><strong>'+e(capture)+'</strong>'+textBtn('编辑文库','edit-lib','data-index="'+group.index+'" aria-label="编辑文库 '+e(capture)+'"')+'</div>'+
        '<table aria-label="'+e(capture)+' 登记差异"><thead><tr><th>字段</th><th>已登记</th><th>新来源</th></tr></thead><tbody>'+group.rows.join('')+'</tbody></table>'}).join('')+'</div></details>';
  }else contents=e(issue||'');
  return '<div class="stage-source-message" data-stage-source-error="'+e(role)+'" '+(contents?'':'hidden')+'>'+contents+'</div>';
}
function showSourceIssue(context,detail){
  if(context.project!==S.project?.id||context.tool!==S.tool)return;
  sourceMessages.set(inputViewKey(context.role),detail);
  const region=q('[data-stage-source-error="'+CSS.escape(context.role)+'"]');
  if(region){region.textContent=detail;region.hidden=false}
  toast(detail,true);
}
function stageBinding(step=S.step){
  S.draft.bindings??={};
  return S.draft.bindings[step]??={};
}
function inputSnapshot(){
  const {libraries,reference,custom_reference,referenceChosen}=S.draft;
  const bindings=structuredClone(S.draft.bindings||{}),prior=S.project?.stage_inputs?.bindings||{};
  // Opening a tool materializes an empty selector. It is not an intentional source edit.
  for(const [step,binding] of Object.entries(bindings)){
    if(binding.objects){
      for(const [tool,source] of Object.entries(binding.objects)){
        if(!source.file&&!source.parent&&source.mode==='file'&&!prior[step]?.objects?.[tool])delete binding.objects[tool];
      }
      if(!Object.keys(binding.objects).length&&!prior[step]?.objects)delete binding.objects;
    }
    if(!Object.keys(binding).length&&!prior[step])delete bindings[step];
  }
  const aux=Object.fromEntries(Object.entries(S.draft.params).filter(([key])=>savedAuxFields.includes(key)));
  return structuredClone({libraries,bindings,reference,custom_reference,...(referenceChosen!==undefined?{referenceChosen}:{}),
    ...(S.draft.quantification_reference?{quantification_reference:S.draft.quantification_reference}:{}),aux});
}
function keepNewerEdits(sent,local,merged){
  if(JSON.stringify(sent)===JSON.stringify(local))return merged;
  if(local&&typeof local==='object'&&!Array.isArray(local)){
    const result={...merged};
    for(const key of new Set([...Object.keys(sent||{}),...Object.keys(local)])){
      if(!(key in local)){delete result[key];continue}
      const value=keepNewerEdits(sent?.[key],local[key],merged?.[key]);
      if(value===undefined)delete result[key];else result[key]=value;
    }
    return result;
  }
  return local;
}
function installStageInputs(settings){
  for(const key of ['libraries','bindings','reference','custom_reference','referenceChosen','quantification_reference']){
    if(key in settings)S.draft[key]=settings[key];else delete S.draft[key];
  }
  for(const key of savedAuxFields)delete S.draft.params[key];
  Object.assign(S.draft.params,settings.aux||{});
  save();
}
function updateInputSaveNotice(){
  const box=q('#stageSaveNotice'),state=S.project&&projectInputStates.get(S.project);
  if(!box)return;
  const text=state?.error||(state?.last?'正在保存本项目的输入，保存完成后可执行。':state?.legacy?'当前服务保存本窗口的输入。多人或多窗口同时编辑同一项目时，请先重启本地服务以启用输入合并和冲突保护。':'');
  box.hidden=!text;box.textContent=text;
  box.classList.toggle('warn',!!state?.error||(!state?.last&&!!state?.legacy));
  if(state?.conflict){
    box.insertAdjacentHTML('beforeend',' '+textBtn('刷新项目输入','reload-stage-inputs'));
  }
  updateExecutionButtons();
}
function validateInputSave(){
  const state=S.project&&projectInputStates.get(S.project);
  if(state?.error)throw Error(state.error);
  if(state?.last)throw Error('项目输入正在保存，完成后可执行此操作。');
}
function persistInputs(){
  save();
  const project=S.project;if(!project||S.boot.read_only)return Promise.resolve();
  let state=projectInputStates.get(project);
  if(!state){
    state={legacy:!S.boot.stage_settings_merge};projectInputStates.set(project,state);
  }
  const settings=inputSnapshot(),previous=state.last;
  const ticket={settings,baseline:structuredClone(previous?.settings||project.stage_inputs||{})};
  state.last=ticket;
  updateInputSaveNotice();
  const send=async()=>{
    try{
      if(state.conflict)throw Object.assign(Error(state.error),{status:409});
      // A rejected or unsent predecessor did not advance this tab's observed baseline.
      if(previous?.failed)ticket.baseline=previous.baseline;
      const reply=await api('/api/stage-settings',{project:project.id,settings,baseline:ticket.baseline});
      const merged=reply.merge_supported&&reply.settings?reply.settings:settings;
      state.legacy=!reply.merge_supported;state.error='';
      if(S.project===project){
        const local=keepNewerEdits(settings,inputSnapshot(),merged);
        project.stage_inputs=structuredClone(merged);installStageInputs(local);
      }
    }catch(error){
      ticket.failed=true;error.inputSaveFailure=true;
      if(!state.conflict){
        state.conflict=error.status===409;
        state.error=state.conflict?'多窗口编辑冲突。'+error.message:'输入未保存。'+error.message+' 请重新选择输入后再试。';
      }
      if(S.project===project)announce(state.error,true);
      throw error;
    }finally{
      if(state.last===ticket)state.last=null;
      if(S.project===project)updateInputSaveNotice();
    }
  };
  inputSaves=inputSaves.catch(()=>{}).then(send);
  return inputSaves;
}
function renderBoundInput(updatedRole){
  // Preserve the focused draft if a previous input finishes saving during an edit.
  const active=document.activeElement,key=active?.dataset.param;
  const sourceButton=active?.dataset.act&&auxiliarySourceRoles.includes(active.dataset.role);
  const selector=sourceButton?'[data-act="'+CSS.escape(active.dataset.act)+'"][data-role="'+CSS.escape(active.dataset.role)+'"]':
    key?'[data-param="'+CSS.escape(key)+'"]':active?.id?'#'+CSS.escape(active.id):'';
  const editing=selector&&active.tagName==='INPUT'&&active.closest('#workSettings'),raw=editing?active.value:null;
  const cursor=editing&&active.type==='text'?[active.selectionStart,active.selectionEnd]:null;
  render();
  if(editing||sourceButton){
    const input=q('#workSettings '+selector);
    if(input){
      for(let panel=input.closest('details');panel;panel=panel.parentElement?.closest('details'))panel.open=true;
      if(editing&&key!==updatedRole)input.value=raw;
      input.focus({preventScroll:true});
      if(cursor&&key!==updatedRole)input.setSelectionRange(...cursor);
    }
  }
}
function compatibleLibs(step=S.step){
  return S.draft.libraries.filter(l=>{
    if(step===1)return l.kind==='fastq';
    if(['call','ambient'].includes(S.tool))return l.kind==='raw';
    if(['qc','compare_gene_ids','joint'].includes(S.tool))return l.kind!=='fastq';
    if(S.tool==='merge'&&l.kind==='raw')return !!l.filtered_path;
    return !['raw','fastq'].includes(l.kind);
  });
}
// The persisted id locates a source row (also used by file browsing and saved selections).
// capture_id is the physical capture supplied by the researcher or an upstream task.
function captureId(lib){return lib.upstream_capture||lib.capture_id||lib.id}
function sourceRowId(capture,exclude,reserved){
  let key=capture,n=2;
  while(reserved?.has(key)||S.draft.libraries.some(l=>l!==exclude&&l.id===key))key=capture+'-'+n++;
  return key;
}
function scientificLibraries(libraries){
  const rows=libraries.map(lib=>{
    if(lib.capture_id_needs_confirmation)throw Error('请在文库列表中编辑待确认的输入，填写物理捕获 ID。');
    if(!lib.capture_id&&!lib.upstream_capture&&S.draft.libraries.some(other=>
      other!==lib&&other.kind==='raw'&&other.filtered_path===lib.path&&captureId(other)!==lib.id)){
      throw Error('旧项目的候选矩阵与原始液滴登记了不同的捕获 ID。请重新绑定原样本表或编辑本输入，确认物理捕获 ID。');
    }
    if(['joint','qc','merge'].includes(S.tool)){
      const usesCandidate=lib.kind==='raw'&&lib.filtered_path&&['qc','merge'].includes(S.tool);
      const issue=usesCandidate?'':countLayerIssue(lib,lib.counts_layer);
      if(issue)throw Error(captureId(lib)+'：'+issue);
    }
    const {capture_id,h5ad_sources,...row}=lib;
    return {...row,id:captureId(lib)};
  });
  if(new Set(rows.map(l=>l.id)).size!==rows.length)throw Error('同一捕获同时选中了多个来源，请在本步保留一个输入。');
  return rows;
}
function countLayerIssue(lib,choice){
  const sources=lib.h5ad_sources;
  if(!sources)return '';
  if(!choice)return sources.automatic?'':'请在“编辑文库”选择有来源的原始 UMI 计数层。';
  if(choice==='X')return sources.has_x&&!sources.logged_x?'':'X 缺失或带有 log1p 标记，请选择原始 UMI 层。';
  return !sources.truncated&&!sources.layers.includes(choice)?'本文件中没有名为 '+choice+' 的计数层。':'';
}
function countLayerText(lib){
  if(!/\.h5ad$/i.test(lib.path||''))return '';
  const source=lib.counts_layer||lib.h5ad_sources?.automatic;
  if(source)return (lib.counts_layer?'':'自动读取 ')+(source==='X'?'X':'layers/'+source);
  return lib.h5ad_sources?'待选择原始 UMI 层':'自动读取 layers/counts，缺失时读取 X';
}
function stageLibraries(step=S.step){
  const binding=stageBinding(step),selected=binding.toolIds?.[S.tool]??binding.ids,libs=compatibleLibs(step);
  if(Array.isArray(selected))return libs.filter(l=>selected.includes(l.id));
  const preferred=new Map();
  for(const lib of libs){
    if(!lib.upstream_capture)continue;
    const previous=preferred.get(lib.upstream_capture);
    if(S.tool==='qc'&&previous&&previous.kind!=='raw'&&lib.kind==='raw')continue;
    preferred.set(lib.upstream_capture,lib);
  }
  return libs.filter(l=>{const chosen=preferred.get(captureId(l));return !chosen||l===chosen});
}
function activeModule(step=S.step){
  return S.tool;
}
function moduleInput(){
  const binding=stageBinding();binding.objects??={};
  return binding.objects[activeModule()]??={mode:'file',file:'',parent:''};
}
function auxField(label,role,placeholder=''){
  const directory=indexDirectoryRoles.includes(role),attrs='data-role="'+role+'"';
  const pick=directory?btn('选本机目录','stage-directory','folder','',attrs):btn('选文件','stage-pick','file','',attrs);
  const upload=directory?btn('上传索引目录','stage-upload-folder','install','',attrs):btn('上传','stage-upload','install','',attrs);
  return '<div class="field full"><span>'+e(label)+'</span><div class="inline"><input class="inline-input" data-param="'+role+'" data-kind="text" aria-label="'+e(label)+'" placeholder="'+e(placeholder)+'" value="'+e(param(role,''))+'">'+pick+upload+'</div>'+sourceMessage(role)+'</div>';
}
function sourceButtons(role,folder=false){
  const attrs='data-role="'+role+'"';
  return '<div class="stage-buttons">'+btn('选择本机文件','stage-pick','file','',attrs)+
    (folder?btn('本机目录','stage-directory','folder','',attrs):'')+
    btn('上传文件','stage-upload','install','soft',attrs)+(folder?btn('上传文件夹','stage-upload-folder','folderOpen','',attrs):'')+'</div>';
}
function sourcePathForm(role){
  return '<details class="stage-path"><summary>输入本机路径</summary><div class="inline"><input class="inline-input" id="stagePath-'+role+'" aria-label="数据路径" placeholder="文件或目录的完整路径">'+btn('使用此路径','stage-path','arrow','','data-role="'+role+'"')+'</div></details>'+sourceMessage(role);
}
function captureDesignText(lib){
  const sample=hasDesignValue(lib.sample)&&!lib.sample_is_capture_default?'样本 '+lib.sample:
    lib.source_manifest&&!lib.sample_is_capture_default?'样本见逐条码记录':'生物样本未登记';
  const selectedFile=lib.upload_file_index?' · 所选第 '+lib.upload_file_index+' 个文件，'+Number(lib.upload_file_bytes).toLocaleString('zh-CN')+' 字节':'';
  const source=lib.capture_id_needs_confirmation?
    '请编辑并填写物理捕获 ID · '+(/\.h5(ad)?$/i.test(lib.path)?lastName(lib.path):'MEX 矩阵')+selectedFile:'';
  const paired=lib.kind==='raw'&&lib.filtered_path?(['qc','merge'].includes(S.tool)?'本步使用配对候选矩阵':'已配对候选矩阵'):
    lib.kind!=='raw'&&lib.raw_path?'已配对原始液滴':'';
  return [source,sample,lib.organ,hasDesignValue(lib.batch)?'批次 '+lib.batch:'',lib.condition,lib.modality,
    kindLabels[lib.kind]||lib.kind,paired].filter(hasDesignValue).join(' · ');
}
function hasDesignValue(value){return value!=null&&!['','unspecified','未登记'].includes(String(value).trim().toLowerCase())}
function matchedLibraries(libs){
  if(libs.length<=6)return libs;
  const terms=(librarySearches.get(inputViewKey())||'').trim().normalize('NFKC').toLowerCase().split(/\s+/).filter(Boolean);
  return libs.filter(l=>{
    const text=[captureId(l),l.sample,l.batch,l.condition,l.organ,l.species,l.modality,l.path].filter(Boolean).join(' ').normalize('NFKC').toLowerCase();
    return terms.every(word=>text.includes(word));
  });
}
function librarySelectionBody(libs,selected){
  const matches=matchedLibraries(libs),ids=new Set(selected.map(l=>l.id));
  const query=libs.length>6&&(librarySearches.get(inputViewKey())||'').trim();
  const matchedSelected=matches.filter(l=>ids.has(l.id)).length,hidden=selected.length-matchedSelected;
  const summary='已选 '+selected.length+' / '+libs.length+' 个文库'+(query?' · 匹配 '+matches.length+' 个 · 筛选外已选 '+hidden+' 个':'');
  const controls=libs.length>6?'<div class="stage-library-actions">'+
    (query&&matches.length&&(hidden||matchedSelected<matches.length)?btn('仅选这 '+matches.length+' 个','stage-only-matches','','','title="选择所有匹配文库，并取消筛选外的选择"'):'')+
    (matchedSelected<matches.length?textBtn(query?'加入全部匹配项':'全选','stage-add-matches'):'')+
    (matchedSelected?textBtn(query?'移除全部匹配项':'清除全部选择','stage-remove-matches'):'')+'</div>':'';
  const rows=matches.map(l=>{
    const i=S.draft.libraries.indexOf(l);
    const capture=captureId(l),alternate=S.draft.libraries.some(other=>other!==l&&captureId(other)===capture);
    const detail=[captureDesignText(l),countLayerText(l),alternate?l.path:'',alternate&&l.qc_tsv?lastName(l.qc_tsv):''].filter(Boolean).join(' · ');
    return '<div class="stage-lib"><label><input type="checkbox" data-stage-lib="'+e(l.id)+'" '+(ids.has(l.id)?'checked':'')+'><span><strong>'+e(capture)+'</strong><small>'+e(detail)+'</small></span></label>'+textBtn('编辑','edit-lib','data-index="'+i+'" aria-label="编辑文库 '+e(capture)+'"')+'</div>';
  }).join('');
  return '<div class="stage-library-summary" role="status">'+e(summary)+'</div>'+controls+
    '<div class="'+(libs.length>6?'stage-library-rows':'')+'">'+(rows||'<p class="hint">没有匹配的文库。请修改筛选词。</p>')+'</div>';
}
function captureInputs(){
  const step=S.step,role=stageRoles[step],libs=compatibleLibs(),sel=stageLibraries();
  const query=librarySearches.get(inputViewKey())||'';
  const filter=libs.length>6?'<label class="field stage-library-search">筛选文库<input id="stageLibrarySearch" type="search" value="'+e(query)+'" placeholder="捕获 ID、样本、批次、组织或路径"></label>':'';
  const sample=S.tool==='qc'&&S.boot.demo_path?textBtn('使用示例矩阵','demo'):'';
  const handoff=handoffTarget()?btn('从项目结果选择','choose-upstream','link','stage-source-link'):'';
  const refTitle=S.tool==='quantify'?'定量参考组装':'细胞器参考基因集';
  const ref=['qc','quantify'].includes(S.tool)?'<details class="accordion"><summary>'+refTitle+' · '+e(displayRef(refOf())||'未指定')+'</summary><div class="fields">'+coreFields()+'</div></details>':'';
  const matrixHelp=['qc','merge','joint'].includes(S.tool)&&role==='counts'?'<p class="hint">H5AD 优先读取 layers/counts。原始 UMI 在其他层时，点击文库的“编辑”选择层名。使用 X 时须确认它保存原始整数计数。</p>':'';
  const sheetHelp=role==='counts'?'<p class="hint">多个捕获可用 TSV 或 CSV 样本表，至少填写 id、path 两列。'+
    (S.tool==='merge'?'可按行提供 qc_tsv、doublets_tsv。doublet_policy 默认为 report，填写 remove 可剔除预测双细胞。':'')+'</p>':'';
  const prepLinks=S.tool==='qc'?toolsInCatalog().filter(t=>t.action!=='qc'&&Object.hasOwn(qcPreparation,t.action)).map(t=>
    '<a href="'+e(toolHref(t.action))+'" data-tool="'+e(t.action)+'">'+e(qcPreparation[t.action])+'</a>'):[];
  const prep=prepLinks.length?'<nav class="qc-prep-links" aria-label="矩阵输入准备"><strong>输入准备</strong>'+prepLinks.join('')+'</nav>':'';
  const form='<p class="stage-help">'+e(perCaptureHelp[S.tool]||inputHelp[role])+'</p>'+matrixHelp+sourceButtons(role,true)+handoff+sourcePathForm(role)+
    (libs.length?'<div class="stage-selection">'+filter+'<div id="stageLibrarySelection">'+librarySelectionBody(libs,sel)+'</div></div>':'')+
    '<div class="actions">'+textBtn('手动登记文库','add-lib')+sample+'</div>'+sheetHelp+prep+ref;
  return card(S.tool==='qc'?'绑定已有矩阵':'绑定输入文库','folderOpen',form,'','stage-input');
}
function parentChoices(jobs,selected){
  return options([['','请选择来源任务'],...jobs.map(j=>[j.id,jobSourceLabel(j)])],selected||'');
}
function inputModes(jobs,selected){
  return options([['file','本机或上传的 H5AD']],selected)+'<option value="parent" '+
    (jobs.length?(selected==='parent'?'selected':''):'disabled')+'>本项目上游任务'+(jobs.length?'':'（暂无兼容结果）')+'</option>';
}
function methodPanel(){
  const step=S.step,module=activeModule(),src=moduleInput(),parents=moduleParents(module);
  if(src.mode==='parent'&&!parents.length){src.mode='file';src.file=''}
  const parent=parents.some(j=>j.id===src.parent)?src.parent:'';
  const unavailable=src.parent&&!parent&&(src.mode==='parent'||!src.file)?
    '<p class="hint">原来源任务已不可用，请重新选择输入。</p>':'';
  const mode='<label class="field">输入来源<select id="stageMode">'+inputModes(parents,src.mode)+'</select></label>';
  const rule={normalize:'非负整数计数，或明确指定的校正层',hvg:'与方法匹配的对数表达或 layers/counts 整数计数',integrate:'obsm/X_pca 以及 obs 中完整的 batch 与 condition 设计',doublets:'未归一化整数计数及每个条码的 obs/capture',features:'已清洗的整数计数，来自 layers/counts 或 X',pca:'对数表达 X 和 var/highly_variable',graph:'主成分 obsm/X_pca 或 X_pca_harmony',umap:'Scanpy 近邻图及距离、neighbors 元数据',leiden:'细胞之间的连通权重矩阵 obsp/connectivities',markers:'对数表达与至少两个细胞分组',annotate:'分组与研究者审核后的 TSV 映射',score_genes:'对数表达与匹配 ID 的 GMT',pseudobulk:'原始整数、独立样本、细胞群与处理；每组至少两个重复',abundance:'样本×细胞群计数与处理，拒绝把细胞当重复',enrichment:'本项目的标记或 pseudobulk 结果与匹配 ID 的 GMT',trajectory:'既有图、细胞分组及正交证据支持的根群或根细胞',communication:'对数表达、至少两个细胞群与植物配受体 TSV'}[module];
  const picker=src.mode==='file'?sourceButtons('object')+sourcePathForm('object')+(src.file?'<div class="stage-bound"><strong>'+e(lastName(src.file))+'</strong><small>'+e(src.file)+'</small></div>':''):
    '<label class="field">来源任务<select id="componentParent">'+parentChoices(parents,parent)+'</select></label>';
  return card('绑定输入对象','layers','<div class="fields">'+mode+'</div><p class="stage-help">'+e(rule)+'</p>'+unavailable+picker+
    btn('从项目结果选择','choose-upstream','link','stage-source-link'),'','stage-input');
}
function addStageLibraries(info,step){
  const captures=info.libraries.map(captureId);
  if(new Set(captures).size!==captures.length)throw Error('同一捕获同时提供了多个来源，请在本步分别绑定并选择一个输入。');
  const selected=new Set(stageLibraries(step).map(l=>l.id));
  const declaredIds=new Set(info.libraries.filter(l=>!l.capture_id_needs_confirmation).map(captureId));
  const conflicts=[];
  const sameSource=(l,row)=>l.path===row.path&&(l.prefix||'')===(row.prefix||'')&&(l.upstream_job||'')===(row.upstream_job||'')&&
    (row.source_manifest||['qc_tsv','corrected_path','corrected_counts_layer','filtered_path','clusters_tsv'].every(k=>(l[k]||'')===(row[k]||'')));
  for(const row of info.libraries.filter(l=>l.source_manifest)){
    const previous=S.draft.libraries.find(l=>sameSource(l,row));
    if(previous&&captureId(previous)!==row.id)throw Error('同一矩阵已登记为 '+captureId(previous)+'。请将原文库 ID 核对为清单中的 '+row.id+' 后再绑定。');
  }
  // Keep independent capture selections when a new source is registered.
  for(const other of [1,2]){
    const binding=stageBinding(other);
    if(other!==step&&!Array.isArray(binding.ids))binding.ids=compatibleLibs(other).map(l=>l.id);
  }
  for(const row of info.libraries){
    // Separately uploaded generic files have no common physical identity.
    let capture=captureId(row);
    let lib=S.draft.libraries.find(l=>sameSource(l,row)&&(row.capture_id_needs_confirmation||captureId(l)===capture));
    if(row.capture_id_needs_confirmation)capture=lib?captureId(lib):sourceRowId('capture',null,declaredIds);
    // A legacy collision is recoverable when the original raw registration explicitly names
    // this candidate path. A numeric suffix alone is also a legitimate capture identifier.
    if(!lib&&S.draft.libraries.some(l=>l.kind==='raw'&&captureId(l)===capture&&l.filtered_path===row.path)){
      lib=S.draft.libraries.find(l=>!l.capture_id&&!l.upstream_capture&&sameSource(l,row)&&
        l.id.startsWith(capture+'-')&&/^\d+$/.test(l.id.slice(capture.length+1)));
    }
    if(lib&&row.upstream_job)Object.assign(lib,{upstream_job:row.upstream_job,upstream_capture:row.upstream_capture});
    if(!lib){
      lib={...row,id:sourceRowId(capture),capture_id:capture};
      S.draft.libraries.push(lib);
    }else{
      lib.capture_id=capture;
      if(row.h5ad_sources)lib.h5ad_sources=row.h5ad_sources;
      if(row.doublets_tsv){
        lib.doublets_tsv=row.doublets_tsv;
        lib.doublet_policy=row.doublet_policy||'report';
      }
      if(row.source_manifest){
        lib.source_manifest=row.source_manifest;
        if(row.source_sample_by_barcode)lib.source_sample_by_barcode=true;
        if(row.sample==='unspecified'&&lib.sample_is_capture_default){lib.sample=row.sample;delete lib.sample_is_capture_default}
      }
      for(const key of Object.keys(libraryDesignLabels)){
        if(!hasDesignValue(row[key])||(key==='sample'&&row.sample_is_capture_default))continue;
        if(!hasDesignValue(lib[key])||(key==='sample'&&lib.sample_is_capture_default)){
          lib[key]=row[key];
          if(key==='sample')delete lib.sample_is_capture_default;
        }else if(lib[key]!==row[key])conflicts.push({id:lib.id,key,incoming:row[key]});
      }
    }
    for(const other of S.draft.libraries){
      if(other!==lib&&captureId(other)===capture)selected.delete(other.id);
    }
    selected.add(lib.id);
  }
  (stageBinding(step).toolIds??={})[S.tool]=[...selected];
  const suggested=qcReference(info.recommended_reference);
  if(S.tool!=='compare_gene_ids'&&S.draft.reference==='none'&&!S.draft.referenceChosen&&suggested!=='none'&&suggested!=='custom'){
    S.draft.reference=suggested;S.draft.referenceNote=info.recommendation?.reason||'';
  }
  return conflicts;
}
function stageContext(role){
  return {role,project:S.project?.id,projectSeq:S.projectSeq,viewRevision:sourceViewRevision,step:S.step,tool:S.tool,module:standalone.includes(S.tool)?S.tool:undefined,params:{...S.draft.params}};
}
async function bindStage(info,context){
  if(!currentSource(context))return;
  let conflicts=[];
  if(info.libraries){
    let libs=info.libraries.map((l,i)=>info.h5ad_sources?.[i]?{...l,h5ad_sources:info.h5ad_sources[i]}:l);
    if(['qc','merge'].includes(context.tool)){
      libs=libs.filter(l=>l.kind!=='fastq'&&(context.tool==='qc'||l.kind!=='raw'||l.filtered_path));
    }
    if(['call','ambient'].includes(context.tool))libs=libs.filter(l=>l.kind==='raw');
    if(!libs.length)throw Error(['call','ambient'].includes(context.tool)?'本工具需要原始液滴矩阵。':'本工具需要候选条码的整数计数矩阵。');
    info={...info,libraries:libs};
    conflicts=addStageLibraries(info,context.step);
  }
  else if(context.role==='object'){
    const binding=stageBinding(context.step);binding.objects??={};
    binding.objects[context.module]={...binding.objects[context.module],file:info.path,mode:'file'};
  }else if(context.role==='custom_reference'){
    S.draft.reference='custom';S.draft.custom_reference=info.path;S.draft.referenceChosen=true;
  }else S.draft.params[context.role]=info.path;
  const key=inputViewKey(context.role);
  if(conflicts.length)sourceMessages.set(key,conflicts);
  else sourceMessages.delete(key);
  markChanged();await persistInputs();
  if(currentSource(context)){
    const returnFocus=document.activeElement?.dataset.role===context.role||document.activeElement?.dataset.act==='custom-pick';
    renderBoundInput(context.role);
    if(context.role==='custom_reference'){
      const input=q('#customReference');
      const details=input?.closest('details');if(details)details.open=true;
      if(returnFocus)input?.focus({preventScroll:true});
    }
    const message=info.libraries?'已加入本步输入 · '+info.libraries.length+' 个文库':'已绑定 '+lastName(info.path);
    if(context.role==='object')announce(message);else toast(message);
  }
}
async function useLocal(path,context){
  if(!currentSource(context))return;
  beginSourceCheck(context,'正在校验 '+(path?.trim()||'输入对象')+'，校验完成后可执行此工具。');
  try{
    if(!path?.trim())throw Error('请提供本机文件或目录路径');
    const info=await api('/api/stage-source',{...context,path:path.trim()});
    await bindStage(info,context);
  }catch(err){
    if(err.inputSaveFailure)return;
    if(!currentSource(context))return;
    showSourceIssue(context,'绑定未完成。'+(path?path+' · ':'')+bindingError(context,err));
  }finally{finishSourceCheck(context)}
}
function selectUpload(context,directory){
  const input=document.createElement('input');input.type='file';
  if(directory)input.webkitdirectory=true;else{input.accept=fileFormats[context.role]||'';input.multiple=['reads','counts','libraries'].includes(context.role)}
  beginSourceCheck(context,directory?'正在选择上传目录。':'正在选择上传文件。');
  input.oncancel=()=>finishSourceCheck(context);
  input.onchange=async()=>{
    if(!input.files.length){finishSourceCheck(context);return}
    if(!currentSource(context))return;
    const files=Array.from(input.files);
    const selectedName=directory?files[0].webkitRelativePath.split('/')[0]:files[0].name;
    beginSourceCheck(context,'正在校验 '+selectedName+'，校验完成后可执行此工具。');
    const meta=new TextEncoder().encode(JSON.stringify({params:context.params,files:files.map(f=>({name:f.webkitRelativePath||f.name,size:f.size}))}));
    const prefix=new DataView(new ArrayBuffer(4));prefix.setUint32(0,meta.length);
    const body=new Blob([prefix,meta,...files],{type:'application/octet-stream'});
    try{
      if(!context.tracked)toast('正在导入 '+files.length+' 个文件…');
      const args={project:context.project,role:context.role,module:context.module};
      const response=await fetch(query('/api/stage-upload',args),{method:'POST',body});
      const info=await response.json();if(!response.ok)throw Error(info.error||'文件导入失败');
      await bindStage(info,context);
    }catch(err){
      if(err.inputSaveFailure)return;
      if(!currentSource(context))return;
      showSourceIssue(context,'导入未完成。'+(directory||files.length===1?selectedName+' · ':'')+bindingError(context,err));
    }finally{finishSourceCheck(context)}
  };input.click();
}
async function pickStageLocal(kind,context){
  beginSourceCheck(context,kind==='directory'?'正在选择本机目录。':'正在选择本机文件。');
  try{
    const result=await api('/api/pick',{kind});
    if(result.path)await useLocal(result.path,context);
  }catch(error){
    if(currentSource(context))showSourceIssue(context,(kind==='directory'?'选择本机目录失败。':'选择本机文件失败。')+bindingError(context,error));
  }finally{finishSourceCheck(context)}
}
async function reuseCapture(job,target,capture=''){
  const ctx=stageContext('counts');
  const data=await getHandoffArchive(ctx.project,job);
  if(ctx.project!==S.project?.id||ctx.tool!==S.tool)return;
  const libs=data.artifacts.filter(a=>a.target===target&&(!capture||a.capture===capture)).map(a=>a.lib);
  if(!libs.length)throw Error('所选任务缺少该捕获的定量矩阵。');
  stageBinding(ctx.step).quantJob=job;
  await bindStage({libraries:libs,recommended_reference:data.reference},ctx);
}
function stageAction(act,el){
  if(['stage-only-matches','stage-add-matches','stage-remove-matches'].includes(act)){
    const matches=matchedLibraries(compatibleLibs()),ids=new Set(act==='stage-only-matches'?[]:stageLibraries().map(l=>l.id));
    for(const lib of matches){if(act==='stage-remove-matches')ids.delete(lib.id);else ids.add(lib.id)}
    return setCaptureSelection(ids,'#stageLibrarySearch');
  }
  const role=el.dataset.role,ctx=stageContext(role);
  if(act==='stage-upload'||act==='stage-upload-folder')return requireProject(()=>selectUpload(stageContext(role),act.endsWith('folder')));
  if(act==='stage-pick'||act==='stage-directory')return requireProject(()=>pickStageLocal(act==='stage-pick'?'file':'directory',stageContext(role)));
  if(act==='stage-path')return requireProject(()=>useLocal(el.parentElement.querySelector('input').value,ctx.project?ctx:stageContext(role)));
}
function setCaptureSelection(ids,focus){
  (stageBinding().toolIds??={})[S.tool]=[...ids];
  q('#toast')?.classList.remove('show');
  markChanged();persistInputs().catch(()=>{});render();q(focus)?.focus({preventScroll:true});
  announce('本步已选 '+ids.size+' 个文库');
}
document.addEventListener('input',ev=>{
  if(ev.target.id!=='stageLibrarySearch')return;
  librarySearches.set(inputViewKey(),ev.target.value);
  q('#stageLibrarySelection').innerHTML=librarySelectionBody(compatibleLibs(),stageLibraries());
});
document.addEventListener('change',ev=>{
  const el=ev.target;
  if(el.hasAttribute('data-stage-lib')){
    const ids=new Set(stageLibraries().map(l=>l.id));if(el.checked)ids.add(el.dataset.stageLib);else ids.delete(el.dataset.stageLib);
    setCaptureSelection(ids,'[data-stage-lib="'+CSS.escape(el.dataset.stageLib)+'"]');
  }else if(el.id==='stageMode'||el.id==='componentParent'){
    finishSourceCheck(pendingSource('object'));
    if(el.id==='stageMode')moduleInput().mode=el.value;
    else moduleInput().parent=el.value;
    persistInputs().catch(()=>{});render();
  }
});

