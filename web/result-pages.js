const pageNames={catalog:'/',flow:'/',work:'/',panes:'/panes',files:'/files',plots:'/plots',report:'/report',runs:'/jobs'};
const jobNames={normalize:'表达归一化',hvg:'高变基因选择',integrate:'Harmony 批次校正',doublets:'双细胞评分',call:'有效条码识别',ambient:'环境 RNA 校正',qc:'逐捕获质控',merge:'文库对齐',analysis:'完整分析',quality:'质控与清洗',from_qc:'从清洗对象继续',recluster:'分辨率比较',quantify:'定量',read_qc:'测序质检',build_reference:'参考构建',features:'归一化与高变基因',pca:'主成分与批次诊断',graph:'邻居图',umap:'UMAP 嵌入',leiden:'Leiden 分区',markers:'探索性标记',annotate:'细胞身份审核',score_genes:'基因集评分',pseudobulk:'细胞群内差异表达',abundance:'差异丰度',enrichment:'功能富集',trajectory:'PAGA 与扩散拟时间',communication:'配受体共表达'};
const standalone=['normalize','hvg','features','pca','integrate','doublets','graph','umap','leiden','markers','annotate','score_genes','pseudobulk','abundance','enrichment','trajectory','communication'];
function moduleParents(name){
  if(name==='enrichment'){
    const source=param('enrichment_source','markers');
    return S.jobs.filter(j=>j.state==='succeeded'&&j.action===source&&(!Array.isArray(j.available_modules)||j.available_modules.includes(name)));
  }
  const stages={features:['quality',...standalone],pca:standalone,graph:['pca','graph','umap','leiden'],umap:['graph','umap','leiden'],leiden:['graph','umap','leiden']};
  const allowed=['analysis','from_qc','recluster',...(stages[name]||[])];
  return S.jobs.filter(j=>j.state==='succeeded'&&(Array.isArray(j.available_modules)?j.available_modules.includes(name):allowed.includes(j.action)));
}
const visual={job:'',plot:'',items:[],sequence:0,loading:false,error:'',pinned:false};
function resetPageState(){resetDock();resetTree();archiveCache.clear();pickedHandoffs.clear();clearJobFilter();resetReport();Object.assign(visual,{job:'',plot:'',items:[],sequence:visual.sequence+1,loading:false,error:'',pinned:false})}
function readRoute(req){
  const action=req.get('tool')||({1:'quantify',2:'qc',3:'features',4:'graph'}[req.get('step')]);
  const flow=workflows().find(row=>row.id===req.get('flow'));
  S.view=Object.keys(pageNames).find(k=>pageNames[k]!=='/'&&pageNames[k]===location.pathname)||
         (['files','plots','report','runs'].includes(req.get('view'))?req.get('view'):action&&(action==='joint'||toolsInCatalog().some(t=>t.action===action))?'work':flow?'flow':'catalog');
  if(S.view==='work'){S.tool=action;S.step=action==='joint'?jointStage():inputStageFor(action)}
  if(S.view==='flow')S.flow=flow.id;
  if(S.view==='catalog'){
    catalogFilter.text=req.get('search')||'';
    const input=req.get('input');
    catalogFilter.input=Object.hasOwn(catalogInputs,input)?input:'';
    if(action)syncRoute(true);
  }
  if(S.view==='runs'){
    jobFilter.exact=req.get('job')||'';
    jobFilter.text=jobFilter.exact||req.get('search')||'';
    jobFilter.state=Object.hasOwn(jobLabels,req.get('state'))?req.get('state'):'';
  }
  if(isDockView())readDockRoute(req);
  if(S.view==='files'||isDockView()){
    S.dir=folderPath(req.get('path'));S.scope=req.get('scope')==='input'?'input':'project';S.scopeLibrary=req.get('library')||'';
  }
  if(S.view==='plots'||isDockView()){visual.job=req.get('job')||'';visual.plot=req.get('figure')||'';visual.pinned=!!(visual.job||visual.plot)}

}
function syncRoute(replace=false){
  const fields={project:S.project?.id||S.unavailableProject};
  if(S.view==='catalog')Object.assign(fields,{search:catalogFilter.text,input:catalogFilter.input});
  if(S.view==='flow')fields.flow=S.flow;
  if(S.view==='runs')Object.assign(fields,{job:jobFilter.exact,search:jobFilter.exact?'':jobFilter.text,state:jobFilter.state});
  if(isDockView())Object.assign(fields,dockRoute());
  if(S.view==='files'||isDockView())Object.assign(fields,{path:S.dir,scope:S.scope==='input'?'input':'',library:S.scope==='input'?S.scopeLibrary:''});
  if(S.view==='plots'||isDockView())Object.assign(fields,{job:visual.job,figure:visual.plot});
  if(S.view==='work')fields.tool=S.tool;
  const next=query(pageNames[S.view]||'/',fields).replace(/\?$/,'');
  if(next!==location.pathname+location.search)history[replace?'replaceState':'pushState']({},'',next);
}
window.addEventListener('popstate',()=>location.reload());
function openPlots(job,figure=''){
  visual.job=job;visual.plot=figure;visual.pinned=true;
  if(S.view==='work'&&!outputJobs().some(candidate=>candidate.id===job)){go('plots');return}
  if(isDockView()){setDockTab('right','plots');loadPlots()}else go('plots');
}
function resultURL(path,download=false){return query('/api/file',{project:S.project.id,path,download:download?'1':''})}
function plotJobs(){return S.view==='work'?outputJobs():S.jobs.filter(j=>j.state==='succeeded')}
function plotJobOptions(jobs){
  const choices=jobs.map(j=>[j.id,jobSourceLabel(j)]);
  const missing=visual.pinned&&!jobs.some(j=>j.id===visual.job);
  return (missing?'<option value="" selected disabled>选择来源任务</option>':'')+options(choices,visual.job);
}
async function loadPlots(){
  if(S.view==='plots')renderNav();
  const seq=++visual.sequence, pid=S.project?.id;
  const jobs=plotJobs();
  if(!visual.pinned&&!jobs.some(j=>j.id===visual.job))visual.job='';
  if(!visual.pinned&&!visual.job&&jobs.length){
    const withPlots=jobs.find(j=>['analysis','from_qc','recluster','quality','pca','umap','leiden','read_qc','markers','trajectory','pseudobulk','abundance','enrichment','communication'].includes(j.action));
    visual.job=(withPlots||jobs[0]).id;
  }
  visual.items=[];visual.loading=true;visual.error='';renderPlots();
  try{
    if(visual.pinned&&!jobs.some(j=>j.id===visual.job)){
      visual.error=visual.job?'当前可查看的任务中找不到指定来源 '+visual.job+'。请核对项目与任务编号，或选择其他来源任务。':
        '图表链接缺少来源任务编号。请核对原链接，或选择来源任务。';
      return;
    }
    if(pid&&visual.job){
      const res=await api(query('/api/plots',{project:pid,job:visual.job}));
      if(seq!==visual.sequence||pid!==S.project?.id)return;
      visual.items=res.items;
      if(!res.items.some(f=>f.id===visual.plot)){
        if(visual.pinned&&visual.plot)visual.error='任务 '+visual.job+' 中找不到指定图表 '+visual.plot+'。请核对图表名称，或从本次任务的图表中重新选择。';
        else visual.plot=res.items[0]?.id||'';
      }
    }
  }catch(err){if(seq===visual.sequence)visual.error=err.message}
  finally{if(seq===visual.sequence){visual.loading=false;if(S.view==='plots'||isDockView()){syncRoute(true);renderPlots()}}}
}
function renderPlots(){
  const jobs=plotJobs();
  const job=jobs.find(j=>j.id===visual.job);
  const item=visual.items.find(x=>x.id===visual.plot);
  const picker='<label class="inline">来源任务 <select id="plotJob" class="inline-input">'+plotJobOptions(jobs)+'</select></label>';
  let main='';
  if(visual.loading)main=empty('picture','正在读取图表','');
  else if(visual.error)main='<div role="status" class="banner warn break">'+e(visual.error)+'</div>';
  else if(!item)main=empty('picture','此任务暂无图表',jobs.length?'选择其他任务或在文件管理器查看产物。':'完成一次质控或分析后，可在此查看结果。');
  else if(item.kind==='interactive')main='<div id="chartMount"></div>';
  else if(item.kind==='partition')main='<div id="partitionMount" class="plot-paper"></div>';
  else if(item.kind==='image')main='<div class="plot-paper"><img id="plotImage" alt="'+e(item.title)+'" src="'+e(resultURL(item.source))+'"></div>';
  else main='<div class="file-reader gallery-report"></div>';
  const tools=item?'<a class="btn" download href="'+e(resultURL(item.source,true))+'">'+icon('install')+(item.kind==='interactive'?'坐标表':item.kind==='partition'?'比较表':'下载')+'</a>'+(item.vector?'<a class="btn" download href="'+e(resultURL(item.vector,true))+'">SVG</a>':''):'';
  const tabs=visual.items.map(x=>'<button type="button" class="plot-tab '+(x.id===visual.plot?'selected':'')+'" aria-pressed="'+(x.id===visual.plot)+'" data-act="select-plot" data-figure="'+e(x.id)+'">'+icon(x.kind==='interactive'?'layers':x.kind==='report'?'report':'picture')+'<span>'+e(x.title)+'</span></button>').join('');
  const bar=job?btn('查看源目录','open-output','folder','','data-path="'+e(job.output)+'"'):'';
  const target=isDockView()?q('#dock-plots'):$main;
  if(!target)return;
  const controls=isDockView()?'<div class="dock-plot-controls">'+(jobs.length?picker:'')+bar+'</div>':hero('结果可视化',displayProject(),bar)+'<div class="plots-bar">'+(jobs.length?picker:'')+'</div>';
  const figureOptions=(visual.plot&&!item?'<option value="" selected disabled>选择图表</option>':'')+options(visual.items.map(f=>[f.id,f.title]),visual.plot);
  target.innerHTML=controls+'<div class="plots-shell"><aside class="plot-side"><div class="pane-heading">本次任务的图表</div>'+(isDockView()?'<select id="dockFigure" class="inline-input" aria-label="选择图表" '+(visual.items.length?'':'disabled')+'>'+figureOptions+'</select>':tabs)+'</aside><section class="plot-main"><div class="plot-heading"><h2>'+e(item?.title||'图表')+'</h2><div class="inline">'+tools+'</div></div>'+main+(item?'<footer class="pane-foot"><span class="mono">'+e(item.source.split('/').pop())+'</span><span>任务 '+e(visual.job)+'</span></footer>':'')+'</section></div>';
  const reader=q('.gallery-report',target);
  if(reader)readPreview(reader,{project:S.project.id,path:item.source},null,'',q('.plot-heading .inline',target));
  const host=q('#chartMount');
  if(host)renderEmbedding(visual.job,host).catch(err=>{if(host.isConnected)host.textContent=err.message});
  const partition=q('#partitionMount');
  if(partition)renderPartition(resultURL(item.source),partition).catch(err=>{if(partition.isConnected)partition.textContent=err.message});
}
function selectPlot(figure){
  if(!visual.items.some(item=>item.id===figure))return;
  visual.plot=figure;visual.pinned=true;visual.error='';
  syncRoute();renderPlots();
  const control=isDockView()?q('#dockFigure'):q('.plot-tab[aria-pressed="true"]');
  control?.focus({preventScroll:true});
}
function renderedBindings(ports){
  const labels=new Map();
  for(const form of [...Object.values(S.boot.tasks||{}),...(S.boot.blocks||[]).map(b=>b.ports)]) {
    for(const p of [...form.inputs,...form.outputs]) labels.set(p.id,p.label);
  }
  const aux={qc_tsv:'逐条码质控表',doublets_tsv:'独立双细胞评分表',doublet_policy:'双细胞处理',raw_path:'背景计数',filtered_path:'候选计数',corrected_path:'校正计数',clusters_tsv:'粗分群',counts_layer:'计数层',prefix:'FASTQ 前缀',native_path:'STARsolo 原生计数',archived_map:'归档映射'};
  function ref(r){
    const extra=Object.keys(aux).filter(k=>r[k]).map(k=>'<br>'+aux[k]+' <code>'+e(r[k])+'</code>').join('');
    const map=r.archived_map?'<br>'+e(r.schema)+' · SHA-256 <code>'+e(r.sha256)+'</code>':'';
    const design=r.capture?captureDesignSummary(r):'';
    return '<code>'+e(r.path||String(r.value))+'</code>'+(r.selector?' <b>'+e(r.selector)+'</b>':'')+(r.capture?' · '+e(r.capture):'')+(design?'<br>'+e(design):'')+extra+map;
  }
  return Object.entries(ports||{}).map(([name,refs])=>'<div class="port-binding"><strong>'+e(labels.get(name)||name)+'<small class="binding-key">'+e(name)+'</small></strong><div>'+refs.map(ref).join('<br>')+'</div></div>').join('');
}
function quantificationDownloads(r,job){
  const projectPath=S.project.path.replace(/\\/g,'/').replace(/\/$/,'')+'/';
  const jobPath=projectPath+'runs/'+job+'/';
  const byFolder=new Map();
  for(const {path} of r.outputs?.products||[]){
    const file=path?.replace(/\\/g,'/');
    if(!file?.startsWith(jobPath))continue;
    const at=file.lastIndexOf('/'),name=file.slice(at+1);
    if(!/^(matrix\.mtx|barcodes\.tsv|(?:features|genes)\.tsv)(?:\.gz)?$/.test(name))continue;
    const folder=file.slice(0,at);
    if(!byFolder.has(folder))byFolder.set(folder,new Map());
    byFolder.get(folder).set(name,file.slice(projectPath.length));
  }
  const sections=[];
  for(const module of r.modules||[]){
    if(module.module!=='quantify')continue;
    const groups=[];
    for(const [port,label] of [['raw','原始液滴矩阵'],['counts','候选条码矩阵']]){
      for(const ref of module.outputs?.[port]||[]){
        const files=byFolder.get(ref.path?.replace(/\\/g,'/').replace(/\/$/,''));
        if(!files)continue;
        const parts=[['matrix.mtx'],['features.tsv','genes.tsv'],['barcodes.tsv']].map(names=>
          names.flatMap(name=>[name+'.gz',name]).find(name=>files.has(name)));
        if(parts.some(name=>!name))continue;
        const links=parts.map(name=>'<a class="btn" download href="'+e(resultURL(files.get(name),true))+'">'+e(name)+'</a>').join('');
        const zip=S.boot.quantification_mex_download&&module.capture?query('/api/quantification-mex',{project:S.project.id,job,capture:module.capture,port}):'';
        const controls=zip?'<div class="actions"><a class="btn" download href="'+e(zip)+'">下载整套 '+(port==='raw'?'raw':'filtered')+' MEX（ZIP）</a></div>'+
          '<details><summary>单独下载文件</summary><div class="actions">'+links+'</div></details>':'<div class="actions">'+links+'</div>';
        groups.push('<div role="group" aria-label="'+e(label)+'"><h4>'+e(label)+'</h4>'+controls+'</div>');
      }
    }
    if(groups.length)sections.push('<details class="accordion"><summary>下载定量矩阵'+(module.capture?' · '+e(module.capture):'')+'</summary><p class="hint">每套矩阵的三个文件放在同一目录。原始液滴和候选条码请分目录保存。</p>'+groups.join('')+'</details>');
  }
  const sheet=sections.length&&S.boot.quantification_sample_sheet?
    '<p><a class="btn" download href="'+e(query('/api/quantification-sample-sheet',{project:S.project.id,job}))+'">下载配套样本表（TSV）</a></p><p class="hint">跨项目使用时，将每个 ZIP 解压到与包同名的目录，把样本表放在这些目录旁。新项目选择该表即可恢复矩阵配对和已登记的样本信息。</p>':'';
  return sections.join('')+sheet;
}
function taskDownloads(r,job){
  if(r.state!=='succeeded')return '';
  const directory='runs/'+job+'/results/';
  const absolute=S.project.path.replace(/\\/g,'/').replace(/\/$/,'')+'/'+directory;
  const outputs=new Set(Object.values(r.outputs||{}).flat().map(file=>file.path?.replace(/\\/g,'/')));
  const names=[
    ['analysis.h5ad','分析对象 H5AD'],['qc.h5ad','质控检查点 H5AD'],
    ['component.h5ad',r.action==='leiden'?'分群 H5AD':'本步结果 H5AD'],
    ['cells.tsv','细胞结果表'],['qc_cells.tsv','逐条码质控表'],['qc_libraries.tsv','逐捕获质控汇总'],['doublets.tsv','双细胞评分表'],
    ['pca_variance.tsv','PCA 方差表'],['cluster_comparison.tsv','分区比较表'],['cluster_samples.tsv','分区样本表'],['cluster_membership_overlap.tsv','分群成员重叠表'],
    ['markers.tsv','完整标记表'],['marker_shortlist.tsv','标记短名单'],['annotation_review.tsv','注释审核表'],['gene_score_report.tsv','基因集评分报告'],
    ['differential_expression.tsv','差异表达表'],['pseudobulk_counts.tsv','pseudobulk 整数计数'],['pseudobulk_samples.tsv','pseudobulk 样本表'],
    ['differential_abundance.tsv','差异丰度表'],['abundance_samples.tsv','样本群计数表'],
    ['enrichment.tsv','功能富集表'],['enrichment_audit.tsv','富集背景审计表'],['trajectory.tsv','扩散拟时间表'],['paga.tsv','PAGA 连接表'],['communication.tsv','配受体结果表']
  ];
  const link=(file,label)=>'<a class="btn" download href="'+e(resultURL(directory+file,true))+'">'+e(label)+'</a>';
  const files=names.filter(([name])=>outputs.has(absolute+name)).map(([name,label])=>link(name,'下载'+label));
  if(r.schema==='plant-task-io/1')files.push(link('task-io.json','下载完整接口清单'));
  return (files.length?'<div class="actions">'+files.join('')+'</div>':'')+quantificationDownloads(r,job);
}
async function showTaskIO(job){
  const pid=S.project.id;
  const origin='<p class="receipt-origin">'+e(S.project.name)+' · '+jobRecordLink(job)+'</p>';
  modalShow('任务输入与输出',origin+'<div class="task-io-body"><p role="status">正在读取本次任务的接口清单…</p></div>','io',true);
  const body=q('.task-io-body',dlg);
  let r;
  try{r=await api(query('/api/task-io',{project:pid,job}))}
  catch(err){
    if(dlg.open&&body.isConnected&&pid===S.project?.id)body.innerHTML='<p role="alert" class="banner warn">'+e(err.message)+'</p>';
    return;
  }
  if(!dlg.open||!body.isConnected||pid!==S.project?.id)return;
  const graph=r.modules?.find(m=>m.module==='graph')?.observed;
  const dimensions=Number.isInteger(graph?.used_dimensions)&&Number.isInteger(graph.input_dimensions)
    ? '<p>本次建图使用 <code>'+e(graph.representation)+'</code> 的前 '+e(graph.used_dimensions)+' 维，输入共有 '+e(graph.input_dimensions)+' 维。</p>':'';
  const prefix=r.schema.endsWith('/legacy')?banner('历史作业按原始收据展示任务级输入和产物。'):r.state!=='succeeded'?banner('任务状态为 '+(jobLabels[r.state]||r.state)+'。当前可检查已登记的输入。'):dimensions;
  const diagnosticText=typeof r.diagnostic==='object'?(r.diagnostic?.message||JSON.stringify(r.diagnostic)):r.diagnostic;
  const diagnostic=diagnosticText?banner('任务诊断：'+diagnosticText,true):'';
  const logs=(r.log_files||[]).map(file=>{
    const name=file.path.replace(/\\/g,'/').split('/').at(-1);
    return '<a class="btn" download href="'+e(resultURL('runs/'+job+'/'+name,true))+'">'+e(name)+'</a>';
  }).join('');
  const logBlock=logs?'<div class="actions">'+logs+'</div>':'';
  const fingerprints=(r.input_files||[]).filter(file=>file.sha256).map(file=>'<div class="port-binding"><code>'+e(file.path)+'</code><br><small>'+e(humanSize(file.bytes))+' · SHA-256 '+e(file.sha256)+'</small></div>').join('');
  const fingerprintBlock=fingerprints?'<details class="accordion"><summary>输入文件字节数与 SHA-256</summary>'+fingerprints+'</details>':'';
  const handoff=(r.state==='succeeded'&&r.action==='leiden'?'<p>逐条码分群保存在 H5AD 的 obs/leiden 中。可将分群和对象中已有的计数、样本字段及表示用于自选的下游分析。</p>':'')+taskDownloads(r,job);
  const partial=r.partial_outputs?.length?'<details class="accordion"><summary>已写入的中间文件（未验收）</summary>'+renderedBindings({files:r.partial_outputs})+'</details>':'';
  const content=prefix+diagnostic+logBlock+handoff+partial+(r.parent_job?'<p>父任务 <code>'+e(r.parent_job)+'</code></p>':'')+'<h3>任务输入</h3>'+renderedBindings(r.inputs)+fingerprintBlock+'<details class="accordion"><summary>任务输出与完整文件清单</summary>'+renderedBindings(r.outputs)+'</details>'+r.modules.map(m=>'<details class="accordion"><summary>'+e(S.boot.blocks.find(x=>x.id===m.module)?.title||m.module)+(m.capture?' · '+e(m.capture):'')+'</summary>'+(m.engine?'<p class="hint">'+e(m.engine)+' · 接口 v'+e(m.version)+'</p>':'')+'<h4>输入</h4>'+renderedBindings(m.inputs)+'<h4>输出</h4>'+renderedBindings(m.outputs)+'<h4>运行参数</h4><pre class="preview-text">'+e(JSON.stringify(m.parameters,null,2))+'</pre>'+(m.observed&&Object.keys(m.observed).length?'<h4>实测指标</h4><pre class="preview-text">'+e(JSON.stringify(m.observed,null,2))+'</pre>':'')+'</details>').join('');
  body.innerHTML=content;
}
async function handleWorkspaceAction(act,el){
  switch(act){
    case 'select-plot':selectPlot(el.dataset.figure);break;
    case 'mkdir-dialog':fileOperation('mkdir');break;
    case 'copy-entry':fileOperation('copy',el.dataset.path);break;
    case 'up-dir':openDir(S.dir.split('/').slice(0,-1).join('/'));break;
    case 'reveal-dir':await api('/api/files/reveal',fileArgs(S.dir));break;
    case 'copy-dir-path':await navigator.clipboard.writeText(S.dirAbsolute);toast('已复制目录路径');break;
    case 'expand-dir':{
      const dir=el.dataset.path;
      if(expandedDirs.has(dir))expandedDirs.delete(dir);
      else {expandedDirs.add(dir);if(!explorerTree.has(dir))await getTree(dir)}
      if(q('#folderTree'))q('#folderTree').innerHTML=folderTreeHTML();break;
    }
    default:return false;
  }
  return true;
}
document.addEventListener('change',ev=>{
  if(ev.target.id==='dockFigure')selectPlot(ev.target.value);
  if(ev.target.id==='plotJob')openPlots(ev.target.value);
  if(ev.target.id==='fileOrder'){fileOrder=ev.target.value;renderExplorer()}
});

