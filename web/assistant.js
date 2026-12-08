"use strict";

// Keep each conversation local to one project and one analysis form.
const assistantDialog = q('#assistantDialog');
const assistantState = {scope:'', controller:null, history:[], reply:null, applied:false};

function assistantTool(){
  if(S.view!=='work')return 'catalog';
  return S.tool==='joint'?jointAction():S.tool;
}
function assistantScope(){
  return [S.project?.id,S.view,S.flow,S.tool,assistantTool(),q('#jointSource')?.value,q('#jointParent')?.value].join('/');
}
function assistantExample(){
  const tool=assistantTool();
  if(tool==='catalog')return '例如：我有两个捕获的过滤计数矩阵，想获得可交给下游的文件，应该从哪里开始？';
  if(['analysis','quality','from_qc'].includes(tool))return '例如：解释这次联合方案的输入、质控决定和交付文件。';
  if(['qc','call','ambient','doublets'].includes(tool))return '例如：解释本步需要哪一种矩阵，以及如何决定阈值。';
  if(['quantify','read_qc','build_reference'].includes(tool))return '例如：需要确认哪些参考文件和建库信息？';
  if(tool==='pca')return '例如：解释主成分数的作用，把本次 PCA 设为 20 维。';
  return '例如：说明本工具的输入、关键参数，以及如何检查输出。';
}
function assistantParameters(){
  const fields=new Map();
  if(S.view!=='work')return fields;
  for(const input of qa('#workSettings [data-param]')){
    const key=input.dataset.param, type=input.dataset.kind;
    const definition=toolFields[key]||(S.tool==='joint'?jointFields[key]:null);
    if(input.disabled||input.closest('[hidden]')||!definition)continue;
    if(!['number','boolean','array','select'].includes(type))continue;
    // Picker controls (including project paths and custom sources) are never sent.
    if(type==='select'&&!definition[3]?.choices)continue;
    let value=input.value.trim();
    if(!value)value=null;
    else if(type==='number')value=Number(value);
    else if(type==='boolean')value=value==='true';
    else if(type==='array')value=value.split(/[,，、;；\s]+/).filter(Boolean).map(Number);
    fields.set(key,{input,value,title:definition[0]});
  }
  return fields;
}
function assistantText(id,text){q(id).textContent=text}
function assistantStatus(message){assistantText('#assistantStatus',message)}
function resetAssistant(){
  assistantState.controller?.abort();
  Object.assign(assistantState,{scope:assistantScope(),controller:null,history:[],reply:null,applied:false});
  q('#assistantQuestion').value='';
  q('#assistantResult').replaceChildren();
  assistantStatus('');
}
function syncAssistant(){
  q('#assistantOpen').hidden=!S.boot.assistant||!!S.boot.read_only;
  if(assistantState.scope&&assistantState.scope!==assistantScope()){
    resetAssistant();
    if(assistantDialog.open)assistantDialog.close();
  }
}
function assistantDisplay(input,value){
  if(value==null||value==='')return '留空';
  if(Array.isArray(value))return value.join(', ');
  if(input.tagName==='SELECT'){
    const choice=Array.from(input.options).find(o=>o.value===String(value));
    if(choice)return choice.textContent;
  }
  return String(value);
}
function drawAssistantReply(){
  const result=q('#assistantResult'), reply=assistantState.reply;
  result.replaceChildren();
  if(!reply)return;
  const answer=document.createElement('p');
  answer.className='assistant-answer';answer.textContent=reply.answer;result.append(answer);
  const current=assistantParameters();
  if(!reply.suggestions.length||assistantState.applied)return;
  const group=document.createElement('fieldset');group.className='assistant-options';
  const legend=document.createElement('legend');legend.textContent='要填入表单的参数';group.append(legend);
  for(const item of reply.suggestions){
    const field=current.get(item.key);
    if(!field||!reply.before.has(item.key))continue;
    const row=document.createElement('label'), check=document.createElement('input');
    row.className='assistant-option';check.type='checkbox';check.checked=true;check.dataset.suggested=item.key;
    const body=document.createElement('span'),title=document.createElement('strong'),reason=document.createElement('small');
    title.textContent=field.title+'：'+assistantDisplay(field.input,reply.before.get(item.key))+' → '+assistantDisplay(field.input,item.value);
    reason.textContent=item.reason;body.append(title,reason);row.append(check,body);group.append(row);
  }
  if(!group.querySelector('input'))return;
  const apply=document.createElement('button');apply.className='btn assistant-apply';apply.type='button';
  apply.id='assistantApply';apply.textContent='填入所选参数';apply.addEventListener('click',applyAssistantParameters);
  result.append(group,apply);
}
function applyAssistantParameters(){
  const {reply,scope}=assistantState;
  if(!reply||scope!==assistantScope())return;
  const fields=assistantParameters(),changes=[];
  try{
    for(const checkbox of qa('#assistantResult [data-suggested]:checked')){
      const key=checkbox.dataset.suggested, field=fields.get(key), item=reply.suggestions.find(s=>s.key===key);
      if(!field||JSON.stringify(field.value)!==JSON.stringify(reply.before.get(key)))throw Error('页面参数已发生变化，请按最新表单重新询问。');
      const raw=Array.isArray(item.value)?item.value.join(', '):String(item.value??'');
      const copy=field.input.cloneNode(true);copy.value=raw;
      if(copy.value!==raw)throw Error(field.title+'的建议值不适用于当前表单。');
      valueOfToolField(copy);
      changes.push({key,raw});
    }
    if(!changes.length)throw Error('请勾选要填入的参数。');
    const resolutions=changes.find(c=>c.key==='resolutions'), selected=changes.find(c=>c.key==='selected_resolution');
    if(resolutions||selected){
      const candidates=resolutions?resolutions.raw.split(',').map(Number):fields.get('resolutions')?.value;
      const main=selected?selected.raw:fields.get('selected_resolution')?.value;
      if(main!=null&&main!==''&&Array.isArray(candidates)&&!candidates.includes(Number(main)))throw Error('主分辨率须在分辨率列表内，请同时选择匹配的两项。');
    }
    for(const {key,raw} of changes){
      const input=assistantParameters().get(key)?.input;
      if(!input)continue;
      input.value=raw;
      input.dispatchEvent(new Event('input',{bubbles:true}));
      input.dispatchEvent(new Event('change',{bubbles:true}));
    }
    assistantState.applied=true;drawAssistantReply();assistantDialog.close();
    const first=assistantParameters().get(changes[0].key)?.input;
    if(first){
      for(let el=first.parentElement;el;el=el.parentElement)if(el.tagName==='DETAILS')el.open=true;
      first.focus();
    }
    toast('已填入所选参数，可在表单中复核并提交。');
  }catch(error){assistantStatus(error.message)}
}
q('#assistantOpen').addEventListener('click',()=>{
  if(assistantState.scope!==assistantScope())resetAssistant();
  const tool=S.view==='work'?currentTool()?.title:null;
  assistantText('#assistantContext',tool||q('#crumb').textContent||'流程总览');
  q('#assistantQuestion').placeholder=assistantExample();
  if(!S.boot.assistant?.configured)assistantStatus('使用前请在工作台所在电脑配置 DEEPSEEK_API_KEY。');
  drawAssistantReply();assistantDialog.showModal();q('#assistantQuestion').focus();
});
q('#assistantClose').addEventListener('click',()=>assistantDialog.close());
q('#assistantForm').addEventListener('submit',async event=>{
  event.preventDefault();
  const question=q('#assistantQuestion').value.trim();
  if(!question||assistantState.controller)return;
  const fields=assistantParameters(), before=new Map(Array.from(fields,([key,v])=>[key,v.value]));
  const controller=new AbortController();assistantState.controller=controller;
  const scope=assistantState.scope;
  q('#assistantAsk').disabled=true;assistantStatus('正在等待 DeepSeek 回复…');
  assistantState.reply=null;assistantState.applied=false;drawAssistantReply();
  try{
    const response=await api('/api/assistant',{tool:assistantTool(),question,
      fields:Array.from(before,([key,value])=>({key,value})),history:assistantState.history.slice(-2)},controller.signal);
    if(scope!==assistantScope()||controller!==assistantState.controller)return;
    assistantState.reply={...response,before};
    assistantState.history=[...assistantState.history,{question,answer:response.answer.slice(0,1600)}].slice(-2);
    q('#assistantQuestion').value='';assistantStatus(response.model);drawAssistantReply();
  }catch(error){
    if(controller===assistantState.controller)assistantStatus(error.message);
  }finally{
    if(controller===assistantState.controller)assistantState.controller=null;
    q('#assistantAsk').disabled=!!assistantState.controller;
  }
});
