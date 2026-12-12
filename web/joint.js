/* Optional combinations use the same project sources, server recipes, workers and receipts as individual tools. */
const jointTool={action:'joint',title:'多步骤联合运行',engine:'选择起点和终点，核对捕获、方法和输出后一次提交。'};
const jointSources=[['matrix','计数矩阵（含原始液滴）'],['fastq','成对 FASTQ'],['checkpoint','本项目的质控检查点']];
const jointGoals=[['quality','质控并合并计数'],['analysis','降维、建图与 Leiden 分群']];
const jointProducts={
  quality:'qc.h5ad（保留条码的整数计数）、qc_cells.tsv（全部候选的去留和原因）、qc_libraries.tsv、质控图及回执',
  analysis:'analysis.h5ad（原始计数层、归一化表达、HVG、PCA、邻居图、UMAP 和分群）、cells.tsv、质控与分群比较表、图及回执'
};
const jointFields={
  run_read_qc:['先运行 FastQC / MultiQC','boolean',true],
  cell_calling:['候选条码来源','select','upstream',{choices:[['upstream','优先使用上游过滤矩阵，缺失时运行 EmptyDrops'],['emptydrops','从未过滤液滴重做 EmptyDrops']]}],
  ambient_mode:['环境 RNA 处理','select','off',{choices:[['off','跳过校正'],['soupx','从同捕获原始液滴运行 SoupX']]}]
};
function jointDraft(){return S.draft.joint??={source:'matrix',goal:'analysis',parent:''}}
function jointCanPreviewQC(libraries){
  return jointDraft().source==='matrix'&&libraries.length>0&&libraries.every(lib=>lib.kind==='matrix'||(lib.kind==='raw'&&lib.filtered_path))&&
    (!libraries.some(lib=>lib.kind==='raw'||lib.raw_path)||param('cell_calling','upstream')==='upstream');
}
function jointStage(){return {matrix:2,fastq:1,checkpoint:3}[jointDraft().source]}
function jointAction(){return jointDraft().source==='checkpoint'?'from_qc':jointDraft().goal}
function captureDesignSummary(lib){
  const fields={sample:'样本',modality:'模态',species:'物种',organ:'器官',condition:'条件',batch:'批次',reference_id:'定量组装'};
  const modalities={snRNA:'单核 snRNA',scRNA:'单细胞 scRNA'};
  return Object.entries(fields).filter(([key])=>lib[key]).map(([key,label])=>
    key==='sample'&&lib.sample_is_capture_default?'生物样本未登记（沿用捕获 ID）':
    label+' '+(key==='modality'?(modalities[lib[key]]||lib[key]):lib[key])).join(' · ');
}
function jointParents(){return S.jobs.filter(job=>job.state==='succeeded'&&job.action==='quality')}
function refreshJointParents(){
  const select=q('#jointParent');
  if(select&&select!==document.activeElement)select.innerHTML=parentChoices(jointParents(),jointDraft().parent);
}
function jointInput(){
  const draft=jointDraft(),checkpoint=draft.source==='checkpoint';
  // Restore the input stage when switching to another project with a different saved starting point.
  S.step=jointStage();
  const source='<label class="field"><span>起点数据</span><select id="jointSource">'+options(jointSources,draft.source)+'</select></label>';
  const goal='<label class="field"><span>分析终点</span><select id="jointGoal">'+options(checkpoint?[jointGoals[1]]:jointGoals,checkpoint?'analysis':draft.goal)+'</select></label>';
  const choice=card('选择起点与终点','layers','<div class="fields">'+source+goal+'</div><p class="hint">交付 '+e(jointProducts[jointAction()==='quality'?'quality':'analysis'])+'</p>');
  if(checkpoint){
    const jobs=jointParents();
    return choice+card('选择质控检查点','folderOpen','<label class="field full"><span>已完成的质控联合任务</span><select id="jointParent">'+parentChoices(jobs,draft.parent)+'</select></label>'+
      '<p class="hint">'+(jobs.length?'继续使用原任务的计数、条码去留、基因轴和细胞器参考。':'本项目尚无 qc.h5ad 检查点。先以“质控并合并计数”为终点完成一次联合运行。')+'</p>');
  }
  const quantRefs=(S.boot.references||[]).filter(r=>!r.qc_only&&!['none','custom'].includes(r.id));
  for(const row of S.boot.reference_assets?.genome_candidates||[]){
    if(!quantRefs.some(ref=>ref.id===row.id))quantRefs.push(row);
  }
  const registry=S.boot.reference_assets?.quantification||[];
  const quant=draft.source!=='fastq'?'':'<label class="field full"><span>读段定量参考组装</span><select id="jointQuantReference">'+
    options([['none','使用指定的索引目录'],...quantRefs.map(ref=>[ref.id,displayRef(ref)+(registry.some(idx=>idx.reference===ref.id&&idx.available)?' · 索引已安装':' · 需选择索引目录')])],selectedReference('quantify'))+
    '</select></label><p class="field full hint">可使用本项目已完成的建库结果，或在定量参数中指定索引目录。该目录优先于已安装索引；细胞器参考按矩阵基因 ID 单独选择。</p>';
  const reference=card('参考设置','database','<div class="fields">'+quant+coreFields()+'</div>');
  return choice+captureInputs()+reference;
}
function jointGroup(title,keys){
  const controls=keys.map(key=>{
    if(key==='quantifier')return quantifierField();
    if(key==='star_index')return auxField('STAR 索引目录',key,'留空使用已安装的所选组装索引');
    if(key==='whitelist')return auxField('条码白名单',key,'留空使用与所选建库布局匹配的白名单');
    if(key==='gene_id_map')return auxField('原始基因 ID 映射',key,'留空使用索引自带的映射');
    const [label,type,fallback,attrs]=jointFields[key]||toolFields[key];
    return field(label,key,type,fallback,attrs);
  }).join('');
  return '<details class="accordion"><summary>'+e(title)+'</summary><div class="fields">'+controls+'</div></details>';
}
let jointReview=null,jointRevision=0,jointBusy=false;
function jointSettings(){
  const source=jointDraft().source,goal=jointAction(),libs=source==='checkpoint'?[]:stageLibraries();
  const background=source==='fastq'||libs.some(lib=>lib.kind==='raw'||lib.raw_path);
  let groups=source==='fastq'?jointGroup('读段质检与 STARsolo 定量',['run_read_qc','quantifier','chemistry','include_introns','star_index','whitelist','gene_id_map','threads','memory_gb']):'';
  if(source==='fastq')groups+='<div id="quantReferenceStatus">'+quantificationReference()+'</div>';
  if(background)groups+=jointGroup('条码识别与环境 RNA',['cell_calling','lower','fdr','niters','retain','ambient_mode','rho','soup_range']);
  if(source!=='checkpoint')groups+=jointGroup('逐捕获质控与矩阵合并',['min_counts','min_genes','mad_multiplier','max_mito_pct','max_plastid_pct','doublet_mode','expected_doublet_rate','feature_join']);
  if(goal!=='quality')groups+=jointGroup('表达与高变基因',['target_sum','analysis_layer','hvg_method','hvg','min_cells_per_gene','batch_hvg'])+
    jointGroup('降维、邻居图与分群',['n_pcs','integration','n_neighbors','min_dist','resolutions','selected_resolution']);
  groups+=jointGroup('随机种子',['seed']);
  return card('联合运行参数','sliders',groups)+card('预览与提交','play',
    '<p class="hint">预览核对本次输入、工具和参数。计算完成后，项目任务内可下载交付文件及回执。</p>'+
    '<p class="hint" data-joint-impact'+(jointCanPreviewQC(libs)?'':' hidden')+'>可先核对各捕获的保留数，再决定质控阈值。预览发生在双细胞处理及跨库基因对齐之前。</p>'+
    '<div class="actions">'+btn('应用低深度 snRNA 敏感性参数','joint-low-depth','sliders')+
    btn('预览联合方案','joint-preview','report','',S.boot.read_only||jointBusy?'disabled':'')+
    btn('预览过滤影响','joint-qc-preview','report','','data-joint-impact'+(jointCanPreviewQC(libs)?'':' hidden'))+'</div>'+
    '<div id="qcPreview" aria-live="polite">'+(jointCanPreviewQC(libs)?qcPreviewHTML():'')+'</div>'+
    '<div id="jointReview" aria-live="polite">'+jointReviewHTML()+'</div>');
}
function jointSpec(){
  validateInputSave();
  if(!S.project)throw Error('请先创建或选择项目。');
  if(pendingSource())throw Error(pendingSource().message);
  const draft=jointDraft(),action=jointAction(),spec=dataSpec(action,draft.source==='checkpoint'?[]:stageLibraries());
  if(draft.source==='checkpoint'){
    if(!jointParents().some(job=>job.id===draft.parent))throw Error('请选择本项目已完成的质控检查点。');
    spec.parent_job=draft.parent;spec.reference='none';delete spec.custom_reference;
  }else{
    if(!spec.libraries.length)throw Error('请至少选择一个与本次起点匹配的物理捕获。');
    if(draft.source==='fastq'&&spec.libraries.some(lib=>lib.kind!=='fastq'||!String(lib.prefix||'').trim()))throw Error('请核对每个捕获的 FASTQ 目录和样本名前缀。');
    if(draft.source==='fastq')spec.quantification_reference=selectedReference('quantify');
    if(spec.reference==='custom'&&!spec.custom_reference?.trim())throw Error('请选择自定义细胞器参考文件。');
    spec.libraries=spec.libraries.map(lib=>{
      const row={...lib};
      // QC and doublets are recomputed in this recipe, independently of other tool drafts.
      for(const key of ['qc_tsv','doublets_tsv','doublet_policy','params'])delete row[key];
      return row;
    });
  }
  spec.params={};
  for(const input of qa('#workSettings [data-param]')){
    try{const value=valueOfToolField(input);if(value!==undefined)spec.params[input.dataset.param]=value}
    catch(error){for(let panel=input.closest('details');panel;panel=panel.parentElement?.closest('details'))panel.open=true;input.focus();input.reportValidity();throw error}
  }
  if(spec.params.selected_resolution!==undefined&&!spec.params.resolutions.includes(spec.params.selected_resolution))throw Error('主分辨率须包含在分辨率列表内。');
  return spec;
}
function jointReviewHTML(){
  if(!jointReview||jointReview.project!==S.project?.id||jointReview.action!==jointAction())return '';
  const {plan,spec}=jointReview,rows=plan.blocks.map(block=>{
    const params=Object.entries(block.parameters||{}).map(([key,value])=>[(jointFields[key]||toolFields[key])?.[0]||key,value==null?'未指定':Array.isArray(value)?value.join(', '):String(value)]);
    return '<li><strong>'+e(block.title)+'</strong> · '+e(block.engine)+(params.length?'<details><summary>本步参数</summary>'+summary(params)+'</details>':'')+
      readLayoutReview(block.read_layouts)+(block.issues?.length?banner(block.issues.join('；'),true):'')+'</li>';
  });
  const bound=stageLibraries();
  const inputs=spec.libraries.map(lib=>{
    const source=bound.find(row=>captureId(row)===lib.id&&row.path===lib.path)||lib;
    return [lib.id,[captureDesignSummary(lib),countLayerText(source)].filter(Boolean).join(' · ')];
  });
  const sources=[];
  for(const lib of spec.libraries){
    if(lib.kind==='fastq'){
      sources.push([lib.id+' · FASTQ',[lib.path,lib.prefix].filter(Boolean).join(' · ')]);
      continue;
    }
    const raw=lib.kind==='raw'?lib.path:lib.raw_path;
    const candidates=lib.kind==='raw'?lib.filtered_path:lib.path;
    if(raw)sources.push([lib.id+' · 原始液滴',raw]);
    if(candidates)sources.push([lib.id+' · 已有候选条码',candidates]);
    const call=spec.params.cell_calling==='emptydrops'||!candidates;
    inputs.push([lib.id+' · 本次候选来源',call?(raw?'从原始液滴运行 EmptyDrops':'运行 EmptyDrops 需要配套原始液滴'):'使用已有候选矩阵']);
  }
  if(spec.parent_job)inputs.push(['来源质控任务',spec.parent_job+' / qc.h5ad']);
  else inputs.push(['细胞器参考',spec.custom_reference||displayRef(refOf(spec.reference))||spec.reference]);
  if(spec.quantification_reference)inputs.push(['定量参考组装',spec.quantification_reference]);
  return '<h3>本次输入</h3>'+summary(inputs)+(sources.length?'<details class="accordion"><summary>核对输入文件路径</summary>'+summary(sources)+'</details>':'')+'<h3>实际执行顺序</h3><ol>'+rows.join('')+'</ol><p>交付 '+e(jointProducts[spec.action==='quality'?'quality':'analysis'])+'</p>'+
    btn('提交联合运行','joint-submit','play','primary',plan.ready&&!S.boot.read_only&&!jointBusy?'':'disabled');
}
function invalidateJointReview(){
  ++jointRevision;jointReview=null;
  if(S.tool==='joint')clearQCPreview();
  const panel=q('#jointReview');if(panel)panel.replaceChildren();
}
async function jointPreviewQC(){
  const spec=jointSpec();
  if(!jointCanPreviewQC(spec.libraries))throw Error('请使用已确定候选条码的矩阵预览过滤影响。');
  const revision=jointRevision,pid=spec.project,sequence=++nextQC;
  const r=await api('/api/qc-preview',{...spec,action:'quality'});
  if(sequence!==nextQC||revision!==jointRevision||pid!==S.project?.id||S.view!=='work'||S.tool!=='joint')return;
  S.preview=r.preview||r;
  const panel=q('#qcPreview');
  if(panel){panel.innerHTML=qcPreviewHTML();chartPreview().catch(err=>toast(err.message,true))}
  toast('逐捕获过滤预览已更新。');
}
async function jointRun(preview){
  if(jointBusy||S.boot.read_only)return;
  const spec=jointSpec(),signature=JSON.stringify(spec),project=spec.project,revision=jointRevision;
  if(!preview&&(!jointReview?.plan.ready||jointReview.signature!==signature)){
    invalidateJointReview();throw Error('输入或参数已更改，请重新预览联合方案。');
  }
  jointBusy=true;
  const controls=qa('[data-act="joint-preview"],[data-act="joint-submit"]');
  controls.forEach(button=>{button.disabled=true;button.setAttribute('aria-busy','true')});
  try{
    if(preview){
      jointReview=null;
      const plan=await api('/api/recipe',spec);
      if(S.project?.id!==project||S.view!=='work'||S.tool!=='joint'||revision!==jointRevision||JSON.stringify(jointSpec())!==signature)return;
      jointReview={plan,spec,signature,project,action:spec.action};
    }else{
      const frozen=structuredClone(spec);
      if(jointReview.plan.gene_id_map_sha256)frozen.params.gene_id_map_sha256=jointReview.plan.gene_id_map_sha256;
      const job=await api('/api/jobs',frozen);
      invalidateJointReview();
      if(S.project?.id!==project)return;
      await pollJobs(false);
      if(S.project?.id!==project)return;
      if(S.view==='work'&&S.tool==='joint'){render();setDockTab('right','jobs')}
      toast('已提交联合任务 '+job.id);
    }
  }finally{
    jointBusy=false;
    for(const button of qa('[data-act="joint-preview"]')){button.disabled=!!S.boot.read_only;button.removeAttribute('aria-busy')}
    const panel=q('#jointReview');if(panel)panel.innerHTML=jointReviewHTML();
    updateExecutionButtons();
  }
}
document.addEventListener('input',event=>{
  if(S.tool==='joint'&&event.target.closest('#workSettings')&&!event.target.matches('#stageLibrarySearch'))invalidateJointReview();
});
document.addEventListener('change',event=>{
  if(S.tool!=='joint'||!event.target.closest('#workSettings'))return;
  const key={jointSource:'source',jointGoal:'goal',jointParent:'parent'}[event.target.id];
  invalidateJointReview();
  if(event.target.id==='jointQuantReference'){
    S.draft.quantification_reference=event.target.value;markChanged();persistInputs().catch(()=>{});render();q('#jointQuantReference')?.focus();
  }
  if(key){
    if(key==='source')leaveSourceView();
    jointDraft()[key]=event.target.value;S.step=jointStage();save();render();
    q('#'+event.target.id)?.focus({preventScroll:true});
  }
});
