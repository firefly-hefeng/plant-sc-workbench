const reportState={selected:new Set(),title:'',note:'',busy:false,generated:null,error:'',initialized:false};
function resetReport(){Object.assign(reportState,{selected:new Set(),title:'',note:'',busy:false,generated:null,error:'',initialized:false})}
function successfulReportJobs(){return S.jobs.filter(job=>job.state==='succeeded')}
function initReport(){
  if(reportState.initialized)return;
  reportState.initialized=true;
  reportState.title=(S.project?.name||'植物单细胞研究')+' · 科研报告';
  reportState.selected=new Set(successfulReportJobs().map(job=>job.id));
}
function reportJobLabel(job){return (jobNames[job.action]||job.action)+' · '+job.id}
function reportFormHTML(){
  const jobs=successfulReportJobs();
  return '<form id="reportForm" class="report-form">'+
    '<div class="report-grid"><section class="report-panel"><h2>报告设置</h2>'+
    '<label class="field full"><span>报告标题</span><input id="reportTitle" maxlength="200" required value="'+e(reportState.title)+'"></label>'+
    '<label class="field full"><span>研究者备注（可选）</span><textarea id="reportNote" rows="5" maxlength="20000" placeholder="研究问题、样本设计、结论边界或后续验证计划。">'+e(reportState.note)+'</textarea></label>'+
    '<p class="hint">备注会明确标注为研究者填写内容，不作为工作台自动生成的科学结论。</p></section>'+
    '<section class="report-panel"><div class="report-section-head"><h2>选择签收任务</h2><div class="inline">'+btn('全选','report-select-all')+btn('清空','report-select-none')+'</div></div>'+
    '<div class="report-job-list" role="group" aria-label="纳入报告的成功任务">'+(jobs.length?jobs.map(job=>'<label class="report-job"><input type="checkbox" data-report-job="'+e(job.id)+'" '+(reportState.selected.has(job.id)?'checked':'')+'><span>'+e(reportJobLabel(job))+'</span><small>'+e(job.ended||job.created||'')+'</small></label>').join(''):empty('history','暂无成功任务','先完成一项分析，再生成科研报告。'))+'</div>'+
    '<p class="hint">图表、表格预览、实际参数、执行环境、科学警告和文件指纹会按所选任务汇总。</p></section></div>'+
    '<div class="report-submit"><span id="reportStatus" role="status">'+e(reportState.error||(reportState.busy?'正在核验产物并生成报告…':''))+'</span><button type="submit" class="btn primary" '+(reportState.busy||!jobs.length?'disabled':'')+'>'+icon('report')+'生成科研报告</button></div></form>';
}
function reportGeneratedHTML(){
  const result=reportState.generated;
  if(!result)return '<section class="report-panel report-guide"><h2>交付内容</h2><ul><li>带图号、图注和替代文本的学术图表</li><li>带表号和截断说明的结果表预览</li><li>实际参数、执行环境、科学警告与完整来源指纹</li><li>可离线打开的单文件 HTML；整页打开后可打印为 PDF</li></ul><p class="hint">SVG 和完整数据表继续从原任务下载；报告自动进入完整项目 ZIP。</p></section>';
  return '<section class="report-panel report-ready"><h2>报告已生成</h2>'+summary([['任务数',result.jobs],['任务 ID',(result.selectedJobs||[]).join(', ')],['图数',result.figures],['表数',result.tables],['文件大小',humanSize(result.bytes)],['SHA-256',result.sha256]])+
    '<p class="mono break">'+e(result.path)+'</p><div class="actions"><a class="btn primary" download href="'+e(resultURL(result.path,true))+'">'+icon('install')+'下载自包含 HTML</a><a class="btn" href="'+e(resultURL(result.manifest,true))+'" download>'+icon('file')+'manifest.json</a></div><p class="hint">整页打开报告后可使用浏览器“打印 → 另存为 PDF”。</p><div id="reportPreview" class="file-reader"></div></section>';
}
function renderReport(){
  initReport();
  $main.innerHTML=hero('科研报告',displayProject()+' · 从签收任务生成可复现的学术交付')+reportFormHTML()+reportGeneratedHTML();
  const form=q('#reportForm');
  if(form)form.addEventListener('submit',generateReport);
  const result=reportState.generated;
  if(result)readPreview(q('#reportPreview'),{project:S.project.id,path:result.path});
}
async function generateReport(event){
  event.preventDefault();
  if(reportState.busy)return;
  reportState.title=q('#reportTitle').value.trim();reportState.note=q('#reportNote').value.trim();
  reportState.selected=new Set(qa('[data-report-job]:checked').map(input=>input.dataset.reportJob));
  reportState.error='';
  if(!reportState.title){reportState.error='请填写报告标题。';renderReport();q('#reportTitle').focus();return}
  if(!reportState.selected.size){reportState.error='请至少选择一个成功任务。';renderReport();return}
  reportState.busy=true;reportState.generated=null;renderReport();
  try{
    const result=await api('/api/project-report',{project:S.project.id,jobs:[...reportState.selected],title:reportState.title,note:reportState.note});
    reportState.generated={...result,selectedJobs:[...reportState.selected]};toast('科研报告已生成');
  }catch(err){reportState.error=err.message;toast(err.message,true)}
  finally{reportState.busy=false;renderReport()}
}
document.addEventListener('change',event=>{
  let changed=false;
  if(event.target.id==='reportTitle'){reportState.title=event.target.value;changed=true}
  if(event.target.id==='reportNote'){reportState.note=event.target.value;changed=true}
  if(event.target.matches('[data-report-job]')){
    if(event.target.checked)reportState.selected.add(event.target.dataset.reportJob);
    else reportState.selected.delete(event.target.dataset.reportJob);
    changed=true;
  }
  if(changed&&reportState.generated){reportState.generated=null;renderReport()}
});
