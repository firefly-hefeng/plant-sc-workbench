/* The registry supplied by the backend defines the executable tools and their ports. */
const archivedWorkflows = [
  {id:'reads', title:'原始读段与定量', actions:['read_qc','build_reference','quantify']},
  {id:'qc', title:'质量控制与清洗', actions:['qc','compare_gene_ids','split_captures','call','ambient','doublets']},
  {id:'matrix', title:'矩阵对齐与合并', actions:['merge']},
  {id:'structure', title:'降维与聚类', actions:['normalize','hvg','features','pca','integrate','graph','umap','leiden']},
  {id:'identity', title:'细胞身份与标记', actions:['markers','annotate','score_genes']},
  {id:'comparison', title:'样本比较与功能富集', actions:['pseudobulk','abundance','enrichment']},
  {id:'dynamics', title:'轨迹与细胞通讯', actions:['trajectory','communication']}
];
const flowGuides = {
  reads:{icon:'database',summary:'检查成对 FASTQ，用同一组装的 FASTA 和 GTF 建立索引，或直接用现有索引定量。',
    inputs:'成对 FASTQ 或参考序列',outputs:'测序质量报告、STAR 索引、液滴计数矩阵'},
  qc:{icon:'sliders',summary:'已有候选条码的整数矩阵可直接做逐捕获质控。原始液滴可先识别有效条码。环境 RNA 校正还需同一捕获的候选计数和粗分群。',
    inputs:'10x MEX、GEX H5、整数 H5AD 或未过滤液滴',outputs:'基因 ID 核对报告、逐捕获矩阵、条码去留表、校正计数或双细胞评分'},
  matrix:{icon:'table',summary:'把一个或多个捕获的整数计数对齐到同一基因轴。已有质控去留表时可按表保留条码，省略时使用输入的全部候选条码。',
    inputs:'逐捕获整数矩阵，可附逐条码质控去留表',outputs:'对齐的整数计数 H5AD、基因轴与计数损失表'},
  structure:{icon:'layers',summary:'从计数、表达、主成分或邻居图进入相应工具。同一张邻居图可分别用于 UMAP 嵌入和 Leiden 聚类。',
    inputs:'带有所需计数、表达、主成分或图的 H5AD',outputs:'主成分、邻居图、二维嵌入或分群编号'},
  identity:{icon:'layers',summary:'先比较各群标记，再由研究者审核细胞身份或计算基因集分数。',
    inputs:'带分组和对数表达的 H5AD',outputs:'标记表、cell_type、注释证据或逐细胞分数'},
  comparison:{icon:'table',summary:'以独立生物样本为重复比较表达和丰度，再用实际检测背景做功能富集。',
    inputs:'原始整数、样本、细胞群与处理',outputs:'pseudobulk DE、差异丰度与 ORA'},
  dynamics:{icon:'layers',summary:'用正交证据确定轨迹根，或基于植物配受体资源提出通讯候选。',
    inputs:'图、细胞标签、根群或植物配受体表',outputs:'PAGA/DPT 或置换检验候选互作'}
};
function workflows(){return S.boot.workflows||archivedWorkflows}
function workflowFor(action){return workflows().find(flow=>flow.actions.includes(action))}
const qcPreparation = {qc:'输入已有矩阵做质控',compare_gene_ids:'核对基因 ID 与注释',split_captures:'按物理捕获拆分'};
// These storage keys predate the workflow directory and also address archived stage files.
function inputStageFor(action){
  if(['read_qc','build_reference','quantify'].includes(action))return 1;
  if(['compare_gene_ids','split_captures','call','ambient','qc','doublets','merge'].includes(action))return 2;
  if(['graph','umap','leiden'].includes(action))return 4;
  if(['markers','annotate','score_genes'].includes(action))return 6;
  if(['pseudobulk','abundance','enrichment'].includes(action))return 7;
  if(['trajectory','communication'].includes(action))return 8;
  return 3;
}
function toolsInCatalog(){
  if(Array.isArray(S.boot.single_tools))return [...S.boot.single_tools,...(S.boot.inspections||[]),...(S.boot.utilities||[]).map(tool=>({
    ...tool,utility:true,engine:'AnnData',
    ports:{inputs:tool.inputs,outputs:tool.outputs}
  }))].filter(tool=>workflowFor(tool.action));
  if(!S.boot.read_only)return [];
  const actions={reads:'read_qc',reference:'build_reference'};
  return (S.boot.blocks||[]).map(b=>({...b,action:actions[b.id]||b.id,module:b.id})).filter(b=>workflowFor(b.action));
}
function currentTool(){return S.tool==='joint'?jointTool:toolsInCatalog().find(t=>t.action===S.tool)}
function toolsForFlow(flow,tools=toolsInCatalog()){
  return flow.actions.map(action=>tools.find(t=>t.action===action)).filter(Boolean);
}
function flowHref(id){return query('/',{project:S.project?.id||S.unavailableProject,flow:id})}
function openFlow(id){
  if(!workflows().some(flow=>flow.id===id))return;
  S.flow=id;
  go('flow');
}
function openTool(action){
  if(action!=='joint'&&!toolsInCatalog().some(t=>t.action===action))return;
  if(S.tool!==action){leaveSourceView();delete S.draft.params.groupby}
  S.tool=action;S.step=action==='joint'?jointStage():inputStageFor(action);S.preview=null;++nextQC;
  dock.left='stage';dock.right='jobs';dock.focus='';visual.job='';visual.plot='';visual.pinned=false;
  go('work');
}
function portsHTML(ports){
  return '<ul class="tool-ports">'+ports.map(p=>'<li><strong>'+e(p.label)+'</strong><small>'+e(p.type)+(p.required?'':' · 条件适用')+'</small></li>').join('')+'</ul>';
}
function toolInterface(tool){
  const practice=tool.practice;
  const brief=toolDescriptions[tool.action];
  if(!tool.ports)return '';
  return '<details class="tool-contract"><summary>'+icon('link')+'<span><strong>输入与输出</strong>'+
    (brief?'<small>'+e(brief.input)+' → '+e(brief.output)+'</small>':'')+
    '</span>'+icon('down')+'</summary><div class="contract-details"><div class="tool-signature"><section><h3>输入</h3>'+portsHTML(tool.ports.inputs)+'</section><section><h3>输出</h3>'+portsHTML(tool.ports.outputs)+'</section></div>'+
    (practice?'<p class="method-note">'+e(practice.review)+'　<a href="'+e(practice.source)+'" target="_blank" rel="noopener">方法依据</a></p>':'')+'</div></details>';
}
function catalogReferenceDetails(){
  const deps=Object.entries(S.boot.tools||{}).map(([name,v])=>[name,(v.available?'已检测':'未就绪')+' · '+(v.detail||v.version||v.path||'')]);
  const refs=(S.boot.references||[]).filter(r=>!['none','custom'].includes(r.id)).map(r=>[r.id,displayRef(r)]);
  const assets=S.boot.reference_assets||{};
  const genomeRows=(assets.genome_candidates||[]).map(r=>[r.label,[r.assembly,r.accession,r.release].filter(Boolean).join(' · ')]);
  const indexRows=(assets.quantification||[]).map(r=>[r.reference+' · '+r.engine,r.available?'索引已安装':'待配置索引']);
  for(const entry of assets.barcode_whitelists||[])indexRows.push([entry.label,entry.name+' · '+(entry.available?'白名单已安装':'待配置白名单')]);
  const organelleRows=assets.organelles?.map(r=>[r.label||r.id,[(r.available?'指纹已核对':'待检查'),r.assembly,r.release,
    r.counts?'线粒体 '+r.counts.mitochondrial+' · 质体 '+r.counts.plastid:'',r.id_namespace,r.scope_note].filter(Boolean).join(' · ')])||refs;
  const lookup=referenceSourceDirectory((assets.discovery_sources||[]).filter(r=>!['pcmdb','scplantdb','plant-ontology'].includes(r.id)));
  const genomes=genomeRows.length?'<section><h3>可下载的基因组与注释</h3>'+summary(genomeRows)+'</section>':'';
  return '<details class="catalog-assets" id="catalogAssets"><summary>'+icon('database')+'本机环境与参考</summary><div class="asset-grid"><section><h3>计算依赖</h3>'+summary(deps)+'</section>'+genomes+'<section><h3>细胞器质控基因集</h3>'+summary(organelleRows)+'</section>'+(indexRows.length?'<section><h3>定量索引与白名单</h3>'+summary(indexRows)+'</section>':'')+'</div></details>'+lookup;
}
function referenceSourceDirectory(sources){
  if(!sources?.length)return '';
  const rows=sources.map(r=>'<li><strong>'+e(r.name)+'</strong> · '+e(r.kind)+'<p>'+e(r.use)+'</p>'+
    '<a href="'+e(r.url)+'" target="_blank" rel="noopener noreferrer">打开 '+e(r.name)+'</a> · '+
    '<a href="'+e(r.documentation)+'" target="_blank" rel="noopener noreferrer">'+e(r.name)+' 来源说明</a></li>');
  return '<details class="accordion"><summary>外部参考数据库与版本归档</summary><ul>'+rows.join('')+'</ul></details>';
}
const toolFields = {
  quantifier:['定量引擎','select','starsolo'],
  chemistry:['建库与条码布局','select','auto',{choices:[['auto','默认 v3 · 12 nt UMI'],['SC3Pv3','10x 3′ v3/v3.1 · 12 nt UMI'],['SC3Pv3_10','v3 白名单 · 短 R1 · 10 nt UMI'],['SC3Pv2','10x 3′ v2 · 737K 白名单 · 10 nt UMI']]}],
  include_introns:['计入内含子','boolean',true],star_index:['STAR 索引目录','text','',{full:true,placeholder:'留空使用所选组装已安装的索引，或填写自建索引目录'}],
  ref_name:['参考名称','text','plant_reference'],
  preserve_gene_ids:['使用可逆编码保留原始基因 ID','boolean',false,{full:true,help:'适用于含分号或空格的 gene_id。建库时核对每个转录本的归属，映射随索引保存，定量后恢复原始基因 ID。'}],
  threads:['计算线程','number',4,{min:1,step:1}],memory_gb:['可用内存（GB）','number',16,{min:1,step:1}],
  min_genes:['最少检测基因数','number',1,{min:0,max:2147483647,step:1}],min_counts:['最少 UMI 数','number',1,{min:0,max:2147483647,step:1}],
  mad_multiplier:['MAD 倍数','number',4,{min:0,max:100,step:'any'}],max_mito_pct:['线粒体比例上限（%）','number','',{min:0,max:100,step:'any'}],
  max_plastid_pct:['质体比例上限（%）','number','',{min:0,max:100,step:'any'}],
  doublet_mode:['双细胞处理','select','report',{choices:[['report','仅报告'],['remove','移除预测双细胞'],['off','跳过检测']]}],
  expected_doublet_rate:['预期双细胞率','number',0.05,{min:.00001,max:.49999,step:'any'}],
  feature_join:['多文库基因集合','select','strict',{choices:[['strict','要求相同基因集合'],['intersection','按交集对齐并报告损失']]}],
  rho:['污染比例（留空自动估计）','number','',{min:0,max:1,step:'any'}],
  soup_range:['背景液滴 UMI 范围','text','0,100',{help:'仅使用非 filtered 且落在该开区间内的液滴估计环境 RNA；低深度 snRNA 可按背景分布调整。'}],
  niters:['蒙特卡洛模拟次数','number',10000,{min:100,max:1000000,step:1}],
  lower:['背景 UMI 上界','number',100,{min:1,max:1000000,step:1}],fdr:['条码调用 FDR','number',.01,{min:0,max:1,step:'any'}],
  retain:['高 UMI 强制保留阈值','text','auto',{help:'auto 使用 emptyDrops knee；Inf 禁用高 UMI 强制保留。实际阈值和 alpha 写入回执。'}],
  hvg:['高变基因数','number',2000,{min:3,max:100000,step:1}],n_pcs:['主成分数','number',30,{min:2,max:500,step:1}],
  hvg_method:['高变基因方法','select','seurat',{choices:[['seurat','Seurat 离散度'],['seurat_v3','Seurat v3（整数计数）']]}],
  analysis_layer:['用于计算的表达层','select','counts',{choices:[['counts','原始计数'],['soupx','SoupX 校正层']]}],
  target_sum:['归一化目标总量','number',10000,{min:1,max:1000000000,step:'any'}],min_cells_per_gene:['最少检出细胞数','number',1,{min:1,step:1}],
  batch_hvg:['按批次选择高变基因','boolean',false],integration:['批次校正','select','none',{choices:[['none','保留原始 PCA'],['harmony','Harmony']]}],
  n_neighbors:['邻居数','number',15,{min:2,max:1000,step:1}],graph_representation:['建图表示','select','auto',{choices:[['auto','采用对象内的表示'],['X_pca','原始 PCA'],['X_pca_harmony','Harmony PCA']]}],
  seed:['随机种子','number',42,{min:0,max:2147483647,step:1}],min_dist:['UMAP 最小距离','number',.5,{min:0,max:1,step:'any'}],
  graph_n_pcs:['建图使用的前几维','number','',{min:1,step:1,placeholder:'留空使用输入的全部维度',help:'从所选 PCA 或 Harmony 表示的第一维起取用。'}],
  resolutions:['Leiden 分辨率','array',[.5,1],{placeholder:'0.5, 1'}],selected_resolution:['主分辨率','number','',{step:'any',min:0,placeholder:'留空使用列表首项'}],
  groupby:['细胞分组字段','text','leiden',{help:'例如 leiden 或 cell_type；须存在于 H5AD 的 obs。'}],
  annotation_map:['审核后的注释映射 TSV','text','',{full:true,placeholder:'包含分组（或 group）与 cell_type，可附 evidence'}],
  gene_sets:['基因集 GMT 文件','text','',{full:true,placeholder:'GMT 中的基因 ID 必须与表达轴一致'}],
  marker_logfc:['标记最小 log fold change','number',.5,{min:0,step:'any'}],
  marker_min_pct:['群内最低检出比例','number',.25,{min:0,max:1,step:'any'}],
  marker_max_reference_pct:['群外最高检出比例','number',.75,{min:0,max:1,step:'any'}],
  marker_top_n:['每群短名单基因数','number',10,{min:1,max:100,step:1}],
  min_set_size:['基因集最少匹配基因数','number',3,{min:1,max:10000,step:1}],
  max_set_size:['基因集最多背景基因数','number',500,{min:1,max:100000,step:1}],
  sample_key:['独立样本字段','text','sample'],
  condition_key:['处理条件字段','text','condition'],
  reference_level:['参照组','text','',{placeholder:'例如 00 hours 或 control'}],
  test_level:['比较组','text','',{placeholder:'例如 08 hours 或 treated'}],
  min_cells:['每份 pseudobulk 最少细胞数','number',10,{min:1,step:1}],
  min_replicates:['每组最少独立样本数','number',2,{min:2,max:100,step:1}],
  enrichment_source:['富集输入来源','select','markers',{choices:[['markers','探索性标记'],['pseudobulk','pseudobulk 差异表达']]}],
  group:['待解释的细胞群','text','',{placeholder:'与来源表的 group 完全一致'}],
  de_fdr:['差异表达 FDR 上限','number',.05,{min:0,max:1,step:'any'}],
  de_logfc:['差异表达 |log2FC| 下限','number',.5,{min:0,step:'any'}],
  de_direction:['差异方向','select','both',{choices:[['both','双向'],['up','比较组上调'],['down','比较组下调']]}],
  root_group:['轨迹根群','text','',{placeholder:'有正交证据支持的起始细胞群'}],
  root_cell:['根细胞（可选）','text','',{placeholder:'留空在根群内按 PCA 极端值定位'}],
  root_extreme:['根群定位方式','select','min',{choices:[['min','第一 PC 最小值'],['max','第一 PC 最大值']]}],
  time_key:['真实时间字段（可选）','text','',{placeholder:'例如 condition；优先按最早时间选根'}],
  time_extreme:['时间锚点方向','select','earliest',{choices:[['earliest','最早时间'],['latest','最晚时间']]}],
  n_dcs:['扩散成分数','number',10,{min:2,max:100,step:1}],
  lr_pairs:['植物配受体 TSV','text','',{full:true,placeholder:'包含 ligand, receptor 两列'}],
  min_pct:['最低检出比例','number',.1,{min:0,max:1,step:'any'}],
  n_perms:['标签置换次数','number',1000,{min:1,max:1000000,step:1}]
};
const perCaptureHelp={
  qc:'逐捕获统计已判定的候选条码。不同参考的捕获可选“尚未指定参考”分别查看 UMI、检出基因数和去留。计算细胞器比例时，按匹配的细胞器基因表分组。',
  call:'每个捕获选择含背景液滴的原始 10x 矩阵。',
  ambient:'每个捕获提供原始液滴矩阵、匹配的候选条码计数和粗分群 TSV。可在文库编辑器填写配套文件。',
  merge:'每个捕获选择一份整数计数矩阵。在文库编辑器可绑定该捕获的 qc.tsv 与独立双细胞评分表。质控表决定条码去留，双细胞评分默认仅报告，也可选择剔除预测双细胞。'
};
function toolParameterKeys(t){
  const keys=(t.settings||[]).filter(k=>k in toolFields||['whitelist','gene_id_map'].includes(k));
  if(t.action==='hvg'&&param('hvg_method','seurat')==='seurat')return keys.filter(k=>k!=='analysis_layer');
  if(t.action==='build_reference'){
    keys.push('genome_candidate','quantifier');
    if(!param('genome_candidate','')||!S.boot.reference_assets?.genome_candidates?.length)keys.push('fasta','gtf');
  }
  if(t.action==='quantify')keys.push('quantifier');
  return [...new Set(keys)];
}
function hvgSourceField(){
  if(param('hvg_method','seurat')==='seurat'){
    return '<p class="stage-help">Seurat 离散度法读取 H5AD 的自然对数归一化表达 X，需有 uns/log1p 记录。高变基因标记写入 var/highly_variable。</p>';
  }
  return field('Seurat v3 的整数计数来源','analysis_layer','select','counts',{
    choices:[['counts','原始整数计数'],['soupx','SoupX 校正整数计数']],
    help:'原始计数优先读取 layers/counts，缺失时读取原始整数 X。校正计数读取 layers/soupx，也须为非负整数。'});
}
function genomeSourceInput(){
  const candidates=S.boot.reference_assets?.genome_candidates||[];
  const value=candidates.length?param('genome_candidate',''):'';
  const selected=candidates.find(row=>row.id===value);
  const choices=[['','上传或选择本机 FASTA 和 GTF'],...candidates.map(r=>[r.id,r.label+' · '+r.assembly])];
  if(value&&!selected)choices.push([value,'已保存的候选不可用 · '+value]);
  const selector=candidates.length?field('参考文件来源','genome_candidate','select','',{choices,full:true}):'';
  let details='';
  if(selected){
    const storage=[];
    if(S.boot.reference_cache)storage.push(['共享公开参考目录',S.boot.reference_cache]);
    if(selected.fasta_bytes&&selected.gtf_plain_bytes){
      const gib=bytes=>(bytes/2**30).toFixed(2)+' GiB';
      const encode=param('preserve_gene_ids',false);
      storage.push(['压缩原件大小',gib(selected.fasta_bytes+selected.gtf_bytes)],
        ['展开空间下限',gib(selected.assembly_bases+selected.gtf_plain_bytes*(encode?2:1))+
         (encode?'（含编码 GTF）':'')+'，另需存放索引与执行临时文件']);
    }
    const namespace=[selected.id_namespace,selected.id_namespace_note].filter(Boolean).join(' · ');
    if(selected.organelle_scope_note)storage.push(['本版细胞器覆盖',selected.organelle_scope_note]);
    const checksums=selected.fasta_checksums_url
      ? [['FASTA 发布方校验值',selected.fasta_checksums_url],['GTF 发布方校验值',selected.gtf_checksums_url]]
      : [['发布方校验值',selected.checksums_url]];
    details='<div class="field full">'+summary([['组装',selected.accession],['注释版本',selected.release],['基因 ID',namespace],...storage])+
      '<p class="hint">'+(S.boot.reference_cache
        ? '执行时核对已登记的公开 FASTA 与 GTF，同一版本的原件可供多个项目复用。'
        : selected.installed_archives_available
        ? '本机已有两份压缩原件，执行时校验并复用。已有项目缓存优先。'
        : '首次执行时下载并校验两个文件，之后可复用项目中的副本。')+'</p>'+
      '<div class="actions">'+[['组装记录',selected.source_url],['FASTA',selected.fasta_url],['GTF',selected.gtf_url],...checksums]
        .map(([label,url])=>'<a class="btn" href="'+e(url)+'" target="_blank" rel="noopener noreferrer">'+e(label)+'</a>').join('')+'</div></div>';
    for(const study of selected.study_references||[]){
      const alternative=candidates.find(r=>r.id===study.genome_candidate);
      const instructions=alternative
        ? '沿用作者参考时，在上方选择“'+alternative.label+' · '+alternative.assembly+'”。也可下载并上传两个原件。'
        : '沿用作者参考时，下载以下两个文件，再在上方选择“上传或选择本机 FASTA 和 GTF”。';
      details+='<section class="field full"><h3>作者矩阵的基因 ID 核对 · <a href="'+e(study.study_url)+'" target="_blank" rel="noopener noreferrer">'+e(study.study)+'</a></h3>'+
        '<p>'+e(study.release)+' · '+e(study.assembly)+'</p><p>'+e(study.finding)+'</p>'+
        '<p class="hint">'+e(instructions)+'</p>'+
        '<div class="actions"><a class="btn" href="'+e(study.fasta_url)+'" target="_blank" rel="noopener noreferrer">作者版 FASTA</a>'+
        '<a class="btn" href="'+e(study.gtf_url)+'" target="_blank" rel="noopener noreferrer">作者版 GTF</a></div></section>';
    }
  }else if(!value){
    details=auxField('基因组 FASTA','fasta')+auxField('基因注释 GTF','gtf')+
      (S.boot.reference_cache?'<p class="field full hint">上传的 FASTA 和 GTF 保存到当前项目的 imports 目录。</p>':'');
  }
  const disk=S.project?.storage;
  const space=Number.isFinite(disk?.free_bytes)
    ? '<p class="field full hint">打开项目时，'+e(disk.drive||'项目所在磁盘')+' 可用 '+(disk.free_bytes/2**30).toFixed(2)+' GiB。</p>' : '';
  return card('参考输入','folderOpen','<div class="fields">'+selector+space+details+'</div>');
}
function toolInput(t){
  if(t.action==='joint')return jointInput();
  if(t.action==='build_reference')return genomeSourceInput();
  return standalone.includes(t.action)?methodPanel():captureInputs();
}
function quantifierField(){
  const info=S.boot.tools?.starsolo;
  const status=info?(info.available?(info.version||'已就绪'):'未就绪'):'';
  return '<label class="field full"><span>定量引擎</span><select data-param="quantifier" data-kind="select">'+
    '<option value="starsolo">STARsolo'+(status?' · '+e(status):'')+'</option></select>'+
    (info&&!info.available?'<small class="hint">'+e(info.detail||'请在本机准备 STARsolo。')+'</small>':'')+'</label>';
}
function quantificationReference(overrides={}){
  const selected=selectedReference('quantify');
  const registry=S.boot.reference_assets?.quantification||[],index=registry.find(r=>r.reference===selected);
  const custom=String(overrides.star_index??param('star_index','')).trim(),whitelist=String(overrides.whitelist??param('whitelist','')).trim();
  const pathKey=value=>{
    const p=String(value||'').replaceAll('\\','/').replace(/\/+$/,'');
    return /^[a-z]:\//i.test(p)||p.startsWith('//')?p.toLowerCase():p;
  };
  const effective=custom?registry.find(r=>pathKey(r.path)===pathKey(custom)):index;
  const identity=effective?.identity||{};
  const description=[effective?.reference,identity.species,identity.assembly,identity.release].filter(Boolean).join(' · ');
  const source=custom?(effective?'已登记索引目录 · '+description:'自定义索引目录 · '+custom):
    index?.available?'已安装 · '+description:'请选择已安装的参考组装或填写自建 STAR 索引目录';
  const chemistry=param('chemistry','auto'),layout=S.boot.chemistry_layouts?.[chemistry];
  const barcodeLength=16,required=layout?barcodeLength+layout.umi_length:null;
  const geometry=layout?summary([
    ['R1 · 条码与 UMI','细胞条码 1–'+barcodeLength+' nt，UMI '+(barcodeLength+1)+'–'+required+' nt；R1 至少 '+required+' nt'],
    ['R2 · cDNA','用于参考基因组比对']
  ])+'<p class="hint">26 nt 的 R1 可匹配短 UMI 的 v3 和 v2。请按建库记录选择相应白名单。</p>':'';
  let builtin=(S.boot.reference_assets?.barcode_whitelists||[]).find(r=>r.chemistries.includes(chemistry));
  if(!builtin&&chemistry!=='SC3Pv2'){
    const legacy=registry.find(r=>r.whitelist_available);
    if(legacy)builtin={label:'10x 3′ v3/v3.1',path:legacy.whitelist,available:true};
  }
  const wl=whitelist?'自定义白名单 · '+whitelist:builtin?.available?'内置 '+builtin.label+' 白名单已就绪':'请安装或填写所选布局的条码白名单';
  const mismatch=custom&&effective&&refOf(selected)?.species&&effective.reference!==selected;
  const notice=mismatch?'<p class="block-error" role="status">'+e('已登记参考 '+selected+' 与填写的索引 '+effective.reference+' 不匹配。请核对本捕获的物种及组装。')+'</p>':'';
  const paths=[['索引目录',custom||(index?.available?index.path:'')],['白名单文件',whitelist||(builtin?.available?builtin.path:'')]].filter(([,value])=>value);
  return geometry+summary([['本次 STAR 索引',source],['本次条码白名单',wl]])+notice+
    (paths.length?'<details class="accordion"><summary>查看完整文件路径</summary>'+summary(paths)+'</details>':'');
}
function readLayoutReview(layouts=[]){
  return layouts.map(layout=>{
    const pairs=layout.read_pairs||[],end=layout.umi_start+layout.umi_length-1;
    const rows=[['文库布局',layout.chemistry+' · '+layout.feature],
      ['R1 · 条码与 UMI','CB '+layout.cb_start+'–'+(layout.cb_start+layout.cb_length-1)+' nt，UMI '+layout.umi_start+'–'+end+' nt'],
      ['条码白名单',layout.whitelist]];
    for(const pair of pairs){
      rows.push(['R1 首条读段 · '+pair.first_r1_length+' nt',pair.r1],['R2 首条 cDNA · '+pair.first_r2_length+' nt',pair.r2]);
    }
    return '<section><h4>'+e(layout.capture)+' · 读段布局</h4>'+summary(rows)+'</section>';
  }).join('');
}
function toolSettings(t){
  if(t.action==='joint')return jointSettings();
  if(t.action==='compare_gene_ids')return geneComparisonSettings();
  const settingHTML=toolParameterKeys(t).map(key=>{
    if(key==='quantifier')return quantifierField();
    if(key==='whitelist')return auxField('条码白名单（可使用内置文件）','whitelist');
    if(key==='gene_id_map')return auxField('原始基因 ID 映射（可选）','gene_id_map','留空使用索引配套映射，或选择匹配的映射 JSON');
    if(key==='annotation_map')return auxField('审核后的注释映射 TSV','annotation_map','包含分组（或 group）与 cell_type，可附 evidence');
    if(key==='gene_sets')return auxField('基因集 GMT 文件','gene_sets','GMT 中的基因 ID 必须与表达轴一致');
    if(key==='lr_pairs')return auxField('植物配受体 TSV','lr_pairs','包含 ligand, receptor 两列');
    if(!(key in toolFields))return '';
    if(t.action==='hvg'&&key==='analysis_layer')return '';
    const [label,type,fallback,attributes]=toolFields[key];
    if(indexDirectoryRoles.includes(key)&&S.boot.index_directory_roles?.includes(key))return auxField(label,key,attributes?.placeholder);
    const control=field(label,key,type,fallback,attributes);
    return t.action==='hvg'&&key==='hvg_method'?control+'<div id="hvgSource" class="field full">'+hvgSourceField()+'</div>':control;
  }).join('');
  return card('工具参数与执行','sliders','<div class="fields">'+settingHTML+'</div>'+
    (t.action==='quantify'?'<div id="quantReferenceStatus">'+quantificationReference()+'</div>':'')+'<div class="actions">'+
    btn('执行'+t.title,'job-'+t.action,'play','primary')+(t.action==='quantify'?btn('预览读段布局','quantify-preview','report'):'')+(t.action==='qc'?btn('核对参考覆盖','reference-coverage','database')+btn('预览过滤影响','qc-preview','report'):'')+'</div>'+(t.action==='qc'?'<div id="qcPreview">'+qcPreviewHTML()+'</div>':''));
}
