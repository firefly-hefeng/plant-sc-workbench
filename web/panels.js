function qcPreviewHTML(){
  if(!S.preview)return '';
  const t=S.preview, libs=t.libraries||[];
  if(t.stage==='reference_coverage'){
    const cell=v=>e(nfmt(v.matched)+' / '+nfmt(v.catalog)+(v.catalog===0?' · 参考未收录':v.measurable?' · 可测':' · 不可测'));
    return '<div class="rule"></div><h3>参考覆盖 · '+e(t.reference.label||t.reference.id)+'</h3>'+
      '<div class="scroll" role="region" aria-label="参考覆盖" tabindex="0"><table class="table"><caption>各捕获匹配的表达基因数 / 参考基因数</caption>'+
      '<thead><tr><th scope="col">捕获</th><th scope="col">表达基因 ID</th><th scope="col">线粒体</th><th scope="col">质体</th></tr></thead><tbody>'+
      libs.map(l=>'<tr><th scope="row">'+e(l.id)+'</th><td>'+e(nfmt(l.expression_gene_ids))+'</td><td>'+cell(l.compartments.mitochondrial)+'</td><td>'+cell(l.compartments.plastid)+'</td></tr>').join('')+
      '</tbody></table></div><p class="hint">匹配依据为特征表中的基因 ID。没有匹配基因时，该区室的 UMI 百分比不可测。</p>';
  }
  let out='<div class="rule"></div><h3>过滤预览</h3><p>双细胞处理前，共输入 '+e(nfmt(t.input_cells))+' 个条码，保留 '+e(nfmt(t.retained_cells))+' 个，剔除 '+e(nfmt(t.input_cells-t.retained_cells))+' 个。</p>';
  out+='<div class="scroll section-gap" role="region" aria-label="逐捕获过滤结果" tabindex="0"><table class="table"><caption>每个捕获的过滤结果</caption><thead><tr><th scope="col">捕获</th><th scope="col">输入条码</th><th scope="col">保留条码</th><th scope="col">剔除条码</th><th scope="col">命中多条规则</th><th scope="col">UMI 中位数</th><th scope="col">检出基因中位数</th></tr></thead><tbody>'+
    libs.map(l=>'<tr><th scope="row">'+e(l.id)+'</th>'+[l.input_cells,l.retained_cells,l.input_cells-l.retained_cells,l.multiple_rules??'—',l.median_counts,l.median_genes].map(x=>'<td>'+e(nfmt(x))+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>'+
    '<p class="hint">中位数按本捕获全部输入条码计算。一个条码可命中多条规则，剔除数按条码去重。</p>';
  function coverage(match){
    if(!Number.isInteger(match?.genes_measured)||!Number.isInteger(match?.genes_in_set))return '未提供统计';
    const {genes_measured,genes_in_set}=match;
    const status=genes_in_set===0?' · 参考未收录':genes_measured===0?' · 无匹配':'';
    return e(nfmt(genes_measured)+' / '+nfmt(genes_in_set)+status);
  }
  out+='<div class="scroll section-gap" role="region" aria-label="逐捕获细胞器参考匹配" tabindex="0"><table class="table"><caption>细胞器参考匹配基因数（输入基因轴匹配数 / 参考基因数）</caption>'+
    '<thead><tr><th scope="col">捕获</th><th scope="col">线粒体</th><th scope="col">质体</th></tr></thead><tbody>'+
    libs.map(l=>'<tr><th scope="row">'+e(l.id)+'</th><td>'+coverage(l.matched_genes?.mito)+'</td><td>'+coverage(l.matched_genes?.plastid)+'</td></tr>').join('')+'</tbody></table></div>';
  const rules={empty:'零 UMI',low_counts:'UMI 数低于下限',low_genes:'检出基因数低于下限',
    low_total_counts_MAD:'UMI 数低于捕获内 MAD 阈值',low_n_genes_MAD:'基因数低于捕获内 MAD 阈值',
    high_mito:'线粒体比例超过上限',high_plastid:'质体比例超过上限'};
  for(const l of libs){const counts=l.rule_counts||{};if(Object.keys(counts).length){out+='<details class="accordion"><summary>'+e(l.id)+' · 逐条规则命中数</summary>'+summary(Object.entries(counts).map(([k,v])=>[rules[k]||k,nfmt(v)]))+'</details>'}}
  if(Array.isArray(t.warnings)&&t.warnings.length)out+=banner(t.warnings.join('；'),true);
  out+='<div id="qcScatter" style="min-height:250px"></div><p class="hint">散点图每个捕获最多展示 250 个条码。上表使用全部条码，预览发生在双细胞处理之前。</p>';
  return out;
}
function jobRecordLink(id,compact=false){
  const url=query('/jobs',{project:S.project.id,job:id});
  return '<a class="job-record-link" href="'+e(url)+'" aria-label="打开任务记录 '+e(id)+'">'+(compact?'任务记录':e(id))+'</a>';
}
function jobResolution(job){
  return Number.isFinite(job.selected_resolution)?'主分辨率 '+job.selected_resolution:'';
}
function jobSourceLabel(job){
  return [jobNames[job.action]||job.action,jobResolution(job),dateStr(job.created),job.id.slice(0,8)].filter(Boolean).join(' · ');
}
function jobHTML(j,compact=false){
  const state=j.state||j.status,percent=Number(j.progress),done=state==='succeeded',act=jobTitle(j.action);
  const note=j.message||j.error||'';const message=typeof note==='object'?(note.message||JSON.stringify(note)):note;
  return '<article class="job"><div class="between"><strong class="row-name">'+e([act,jobResolution(j)].filter(Boolean).join(' · '))+'</strong>'+pill(jobLabels[state]||state,state)+'</div><span class="minor break">'+e(dateStr(j.created||j.created_at))+' · '+jobRecordLink(j.id,compact)+'</span>'+
  (['running','queued'].includes(state)&&Number.isFinite(percent)?'<div class="progress" role="progressbar" aria-label="运行进度" aria-valuenow="'+Math.round(percent)+'"><b style="width:'+Math.max(0,Math.min(100,percent))+'%"></b></div>':'')+
  (message?'<span class="'+(state==='failed'?'block-error':'hint break')+'">'+e(message)+'</span>':'')+
  '<div class="job-actions">'+textBtn('输入与输出','task-io','data-id="'+e(j.id)+'"')+(done&&['analysis','quality','from_qc','recluster','read_qc','quantify','pca','umap','leiden'].includes(j.action)?textBtn('查看图表','view-plots','data-id="'+e(j.id)+'"'):'')+(done&&j.output?textBtn('查看结果','open-output','data-path="'+e(j.output)+'"'):'')+(done&&['analysis','quality','from_qc','recluster'].includes(j.action)?textBtn('质控摘要','run-summary','data-id="'+e(j.id)+'"'):'')+(done&&['analysis','from_qc','recluster'].includes(j.action)?textBtn('交互聚类图','view-embedding','data-id="'+e(j.id)+'"'):'')+(['running','queued'].includes(state)?textBtn('取消任务','cancel-job','data-id="'+e(j.id)+'"'):'')+'</div></article>';
}
function updateJobRegion(region,html){
  if(region.jobMarkup===html)return;
  const controls='button[data-act],a.job-record-link';
  const active=region.contains(document.activeElement)?document.activeElement.closest(controls):null;
  region.jobMarkup=html;
  region.innerHTML=html;
  if(active){
    const next=Array.from(region.querySelectorAll(controls)).find(el=>
      el.tagName===active.tagName&&el.getAttribute('href')===active.getAttribute('href')&&
      el.dataset.act===active.dataset.act&&el.dataset.id===active.dataset.id&&el.dataset.path===active.dataset.path);
    if(!next)region.tabIndex=-1;
    (next||region).focus({preventScroll:true});
  }
}
function jobTitle(action){
  return toolsInCatalog().find(t=>t.action===action)?.title || jobNames[action] || action || '分析任务';
}
const jobFilter={text:'',state:'',exact:''};
function clearJobFilter(){Object.assign(jobFilter,{text:'',state:'',exact:''})}
function filterProjectJobs(){
  const region=q('#jobsList');
  if(!region)return;
  const term=jobFilter.text.trim().toLowerCase();
  const filtered=S.jobs.filter(j=>{
    if(jobFilter.state&&jobFilter.state!==(j.state||j.status))return false;
    if(jobFilter.exact)return j.id===jobFilter.exact;
    return !term||[j.id,j.action,jobTitle(j.action),jobNames[j.action],jobResolution(j)].filter(Boolean).join(' ').toLowerCase().includes(term);
  });
  const count=filtered.length+' / '+S.jobs.length+' 项';
  if(q('#jobCount').textContent!==count)q('#jobCount').textContent=count;
  q('#resetJobFilter').hidden=!jobFilter.text&&!jobFilter.state;
  const none=jobFilter.exact?empty('history','没有匹配的任务','请核对项目、完整任务编号和状态，或清除筛选查看本项目任务。'):
    S.jobs.length?empty('history','没有匹配的任务','可更换关键词或选择全部状态。'):
    empty('history','还没有运行记录',S.project?'提交单项计算后可在此查看进度。':'请先选择或创建项目。');
  updateJobRegion(region,filtered.length?filtered.map(j=>jobHTML(j)).join(''):none);
}
function renderRuns(){
  const fields='<div class="task-search"><label>查找任务<input type="search" id="jobSearch" placeholder="任务编号或工具名称" value="'+e(jobFilter.text)+'"></label>'+
    '<label>执行状态<select id="jobStateFilter">'+options([['','全部状态'],...Object.entries(jobLabels)],jobFilter.state)+'</select></label>'+
    '<button type="button" class="text-btn" id="resetJobFilter" hidden>清除任务筛选</button></div>';
  const exportLink=S.project?'<a class="btn" download href="'+e(query('/api/project-export',{project:S.project.id}))+'">'+icon('install')+'导出完整项目</a>':'';
  $main.innerHTML=hero('任务与接口','按任务核对实际输入、运行参数和结果。',exportLink+btn('刷新','refresh-jobs','refresh'))+
    '<div id="queueState" class="hint"></div>'+card('项目任务','history',fields+'<div id="jobsList"></div>','<span id="jobCount" class="minor" role="status"></span>');
  const search=q('#jobSearch'),state=q('#jobStateFilter');
  function update(){filterProjectJobs();syncRoute(true)}
  search.addEventListener('input',()=>{jobFilter.text=search.value;jobFilter.exact='';update()});
  state.addEventListener('change',()=>{jobFilter.state=state.value;update()});
  q('#resetJobFilter').addEventListener('click',()=>{clearJobFilter();search.value='';state.value='';update();search.focus()});
  filterProjectJobs();
}

