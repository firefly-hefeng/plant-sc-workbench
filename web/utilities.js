/* File-based tools use their own published HTTP contracts and atomic output directories. */
function utilityRunKey(){return 'utility/'+(S.project?.id||'local')+'/'+S.tool}
function utilityConfig(action=S.tool){
  S.draft.utilities??={};
  return S.draft.utilities[action]??={};
}
function utilityField(key,label,choices,initial='',wide=false){
  const value=utilityConfig()[key]??initial,attrs='data-utility-param="'+key+'"';
  const control=choices?'<select '+attrs+'>'+options(choices,value)+'</select>':
    '<input '+attrs+' value="'+e(value)+'" '+(key==='output_folder'?'placeholder="留空写入项目 tools 目录下的新文件夹"':'')+'>';
  const hint=key==='counts_layer'?'<small class="hint">留空优先读取 layers/counts，缺失时读取 X。只有 X 保存原始整数 UMI 时才填 X。</small>':'';
  return '<label class="field '+(wide?'full':'')+'"><span>'+e(label)+'</span>'+control+hint+'</label>';
}
function utilityFileInput(){
  return '<div class="field full"><label for="utilityH5ad">输入 H5AD</label><div class="inline">'+
    '<input id="utilityH5ad" class="inline-input" data-utility-param="external_h5ad" value="'+
    e(utilityConfig().external_h5ad||'')+'">'+btn('选择本机 H5AD','utility-pick','file')+'</div></div>';
}
function setUtilityPath(path){
  if(!currentTool()?.utility)return;
  utilityConfig().external_h5ad=path;save();render();
}
function utilitySourceMenu(){
  const items=S.jobs.filter(job=>job.state==='succeeded'&&job.available_modules?.length);
  if(!items.length)return '';
  const paths=items.map(job=>[S.project.path+'/'+job.output+'/'+objectFilename(job),
    (jobNames[job.action]||job.action)+' · '+dateStr(job.created)+' · '+job.id.slice(0,8)]);
  return '<label class="field full"><span>使用项目任务生成的 H5AD</span><select id="utilityProjectSource">'+
    options([['','选择已有结果'],...paths],utilityConfig().external_h5ad||'')+'</select></label>';
}
function utilityInputs(config){
  const val=(key,fallback='')=>String(config[key]??'').trim()||fallback;
  const values={external_h5ad:val('external_h5ad'),output_folder:val('output_folder')};
  values.capture_key=val('capture_key','capture');values.batch_from_capture=val('batch_from_capture')==='true';
  if(val('modality'))values.modality=val('modality');
  if(val('counts_layer'))values.counts_layer=val('counts_layer');
  return values;
}
function saveUtilityAttempt(pid,action,patch){
  if(pid===S.project?.id){Object.assign(utilityConfig(action),patch);save();return}
  // A task may complete after the researcher has switched to a different project.
  try{
    const key='plant-sc-workbench.draft.v2.'+(pid||'unsaved'),draft=JSON.parse(sessionStorage.getItem(key)||'{}');
    draft.utilities??={};draft.utilities[action]={...draft.utilities[action],...patch};
    sessionStorage.setItem(key,JSON.stringify(draft));
  }catch{}
}
function utilityFeedback(config){
  const latest=config.result,failure=config.failure,current=JSON.stringify(utilityInputs(config));
  const matches=snapshot=>snapshot&&JSON.stringify(snapshot)===current;
  let html='';
  if(failure){
    const headline=matches(failure.inputs)?'本次执行失败':'上次执行失败，输入或参数已调整';
    html+='<div class="banner warn" role="alert"><strong>'+e(headline)+'</strong><p>'+e(failure.message)+'</p></div>';
  }
  if(latest){
    const title=failure||!matches(latest.inputs)?'上次成功结果':'本次结果';
    html+='<h3>'+title+'</h3>';
    if(!matches(latest.inputs))html+='<p class="hint">'+(latest.inputs?'以下文件对应先前的输入或参数。':'较早的结果未保存完整参数，请核对来源文件。')+'</p>';
  }
  return html+utilityResult(latest);
}
function refreshUtilityFeedback(){
  const area=q('#utilityFeedback');
  if(area)area.innerHTML=utilityFeedback(utilityConfig());
}
function utilityResult(result){
  if(!result)return '<p class="hint">执行完成后在此查看保存位置、输出和处理记录。</p>';
  const lines=[['捕获数',result.data.libraries.length],...result.data.libraries.map(l=>[
    l.id,l.path+(l.sample==='unspecified'?' · 样本见逐条码记录':l.sample_is_capture_default?' · 未登记独立生物样本':l.sample?' · 样本 '+l.sample:'')])];
  const target=result.folder.replace(/\\/g,'/'),project=S.project?.path.replace(/\\/g,'/').replace(/\/$/,'');
  const files=[['libraries.json','下载文库清单']];
  let browse='';
  if(project&&target.startsWith(project+'/')){
    const relative=target.slice(project.length+1);
    browse='<div class="actions">'+btn('查看输出目录','utility-folder','folder','','data-path="'+e(relative)+'"')+
      files.map(([file,label])=>'<a class="btn" download title="'+e(file)+'" href="'+e(resultURL(relative+'/'+file,true))+'">'+e(label)+'</a>').join('')+'</div>';
  }else{
    lines.push(['输出目录中的文件',files.map(([file])=>file).join('、')]);
  }
  const context=[];
  if(result.completed)context.push(['完成时间',dateStr(result.completed)]);
  const source=result.inputs?.external_h5ad||result.data.input;
  if(source)context.push(['输入 H5AD',source]);
  if(result.inputs?.capture_key)context.push(['物理捕获字段',result.inputs.capture_key]);
  const labels={modality:'模态',counts_layer:'原始整数层',capture_key:'捕获字段',batch_from_capture:'以捕获作为技术批次'};
  const recorded=result.inputs?Object.entries(result.inputs).filter(([key])=>key in labels)
    .map(([key,value])=>[labels[key],typeof value==='boolean'?(value?'是':'否'):value]):[];
  const provenance=recorded.length?'<details class="accordion"><summary>查看本次使用的参数</summary>'+summary(recorded)+'</details>':'';
  const manifestHint='<p class="hint">在计数工具选择本输出目录或其中的 libraries.json 可按原捕获编号绑定。清单中的 unspecified 表示该字段没有统一的库级取值，已知样本和处理条件保存在拆分 H5AD 的逐条码记录中。</p>';
  return summary([...context,['保存位置',result.folder],...lines])+manifestHint+browse+provenance;
}
function renderUtility(tool){
  const file=utilitySourceMenu()+utilityFileInput();
  const attrs=utilityField('capture_key','物理捕获字段',null,'capture')+
    utilityField('counts_layer','H5AD 原始计数位置',null)+
    utilityField('modality','缺失模态时的取值',[['','沿用输入记录'],['scRNA','单细胞'],['snRNA','单核']])+
    utilityField('batch_from_capture','批次缺失时沿用捕获编号',[['false','否'],['true','是']],'false');
  $main.innerHTML=hero(tool.title,tool.engine,btn('新建项目','new-project','plus'))+'<div id="stageSaveNotice" role="status" class="banner" hidden></div>'+toolInterface(tool)+
    card('输入与参数','folderOpen','<div class="fields">'+file+attrs+utilityField('output_folder','新输出目录',null,'',true)+'</div>'+
      '<div class="actions">'+btn('执行'+tool.title,'utility-run','play','primary')+'</div>')+
    card('实际输出','folder','<div id="utilityFeedback">'+utilityFeedback(utilityConfig())+'</div>');
  updateInputSaveNotice();
}
async function runUtility(){
  const action=S.tool,pid=S.project?.id,config=utilityConfig();
  const inputs=utilityInputs(config);
  try{
    if(!inputs.external_h5ad)throw Error('请选择输入 H5AD。');
    if(!inputs.output_folder&&!S.project)return requireProject(()=>{
      if(S.tool===action&&S.view==='work')q('[data-act="utility-run"]')?.click();
    });
    const folder=inputs.output_folder||S.project.path+'/tools/'+action+'-'+crypto.randomUUID().slice(0,8);
    const data=await api('/api/utility/split_captures',{...inputs,output_folder:folder});
    const output=data.output||data.libraries?.[0]?.path.replace(/[\\/][^\\/]+$/,'')||folder;
    saveUtilityAttempt(pid,action,{result:{action,folder:output,data,inputs,completed:new Date().toISOString()},failure:null});
    if(pid===S.project?.id&&S.view==='work'&&action===S.tool)toast('计算完成，文件已保存。');
  }catch(err){
    saveUtilityAttempt(pid,action,{failure:{inputs,message:err.message}});
    if(pid===S.project?.id&&S.view==='work'&&action===S.tool)toast(err.message,true);
  }
  if(pid===S.project?.id&&S.view==='work'&&action===S.tool)refreshUtilityFeedback();
}
document.addEventListener('input',event=>{
  const key=event.target.dataset.utilityParam;
  if(key&&currentTool()?.utility){
    utilityConfig()[key]=event.target.value;save();refreshUtilityFeedback();
  }
});
document.addEventListener('change',event=>{
  if(event.target.id==='utilityProjectSource'&&event.target.value)setUtilityPath(event.target.value);
});
