/* Researcher-facing descriptions complement the machine-readable port registry. */
const toolDescriptions = {
  read_qc: {input:'成对 FASTQ', output:'读段质量报告', data:['reads'], terms:'测序质控 reads R1 R2 FastQC MultiQC'},
  build_reference: {input:'同一组装的 FASTA 和 GTF', output:'定量参考索引', data:['reference'], terms:'基因组 注释 比对 索引 genome reference'},
  compare_gene_ids: {input:'表达矩阵与已收录或自带 GTF', output:'逐库基因 ID 匹配与差异报告', data:['counts','droplets','reference'], terms:'注释版本 gene_id gene IDs 基因轴 参考 比较'},
  quantify: {input:'成对 FASTQ 与 STAR 索引', output:'原始液滴计数，若产生过滤矩阵则一并保存', data:['reads'], terms:'测序 读对 比对 计数 UMI raw filtered'},
  split_captures: {input:'含捕获字段的整数矩阵', output:'各捕获矩阵与文库清单', data:['counts'], terms:'H5AD 拆分 拆库 capture 样本'},
  call: {input:'未过滤的液滴矩阵', output:'候选条码与 FDR', data:['droplets'], terms:'emptyDrops cell calling raw 空液滴 有效细胞 条形码'},
  ambient: {input:'原始液滴、候选计数与粗分群', output:'校正计数与污染率', data:['droplets'], terms:'SoupX 环境RNA 游离RNA 去污染 未过滤液滴'},
  qc: {input:'逐捕获的整数计数', output:'条码质量指标与保留决定', data:['counts'], terms:'QC 质控 筛选 质量 叶绿体 线粒体 核'},
  doublets: {input:'整数计数与物理捕获编号', output:'逐条码双细胞评分', data:['counts'], terms:'Scrublet doublet 双联体 双胞'},
  merge: {input:'单个或多个捕获的整数计数', output:'对齐矩阵与基因轴审计', data:['counts'], terms:'合并 文库 拼接 交集 H5AD'},
  normalize: {input:'原始整数或指定校正层', output:'归一化对数表达', data:['counts'], terms:'归一化 标准化 log1p normalize'},
  hvg: {input:'对数表达或计数层，取决于方法', output:'高变基因标记与统计量', data:['counts','expression'], terms:'特征选择 HVG highly variable genes'},
  features: {input:'历史演示的质控计数', output:'归档对数表达与高变基因标记', data:['counts'], terms:'归档 归一化 高变基因'},
  pca: {input:'对数表达与高变基因标记', output:'主成分坐标与解释方差', data:['expression'], terms:'降维 主成分 PCA HVG'},
  integrate: {input:'已有 PCA、批次与实验条件', output:'Harmony 坐标与批次诊断', data:['pca'], terms:'整合 批效应 batch correction'},
  graph: {input:'选定的 PCA 表示', output:'邻居图、距离与权重', data:['pca'], terms:'建图 邻居图 近邻 KNN neighbors'},
  umap: {input:'Scanpy 邻居图、距离与建图元数据', output:'二维 UMAP 坐标', data:['graph'], terms:'近邻图 降维 可视化 嵌入'},
  leiden: {input:'邻居图的连通权重', output:'含逐条码分群的 H5AD 与分辨率比较', data:['graph'], terms:'近邻图 分群 聚类 簇 clustering Leiden'},
  markers: {input:'对数表达与分组', output:'探索性标记表、效应量和 dotplot', data:['expression'], terms:'标记 marker Wilcoxon 基因 排名 细胞类型'},
  annotate: {input:'分组与审核后的 TSV 映射', output:'cell_type 与注释证据', data:['expression'], terms:'注释 细胞类型 annotation label cell type'},
  score_genes: {input:'对数表达与 GMT 基因集', output:'逐细胞基因集分数', data:['expression'], terms:'模块评分 基因集 signature score genes'},
  pseudobulk: {input:'原始整数、独立样本、细胞群与处理', output:'pseudobulk 差异表达', data:['counts'], terms:'DESeq2 pseudobulk 差异表达 生物重复 condition'},
  abundance: {input:'样本×细胞群计数与处理', output:'差异丰度与比例效应量', data:['counts'], terms:'组成 比例 差异丰度 abundance propeller'},
  enrichment: {input:'标记或 pseudobulk 结果与 GMT', output:'过表达富集与背景审计', data:['expression'], terms:'富集 通路 GO ORA enrichment pathway GMT'},
  trajectory: {input:'既有图、分组与根群或根细胞', output:'PAGA 连接与扩散拟时间', data:['graph'], terms:'轨迹 拟时间 DPT PAGA diffusion trajectory'},
  communication: {input:'对数表达、细胞群与植物配受体 TSV', output:'候选互作与置换检验', data:['expression'], terms:'细胞通讯 配体 受体 communication ligand receptor PlantPhoneDB'}
};
const catalogInputs = {reads:'成对 FASTQ', reference:'FASTA 与 GTF', droplets:'未过滤液滴',
  counts:'整数计数', expression:'归一化表达', pca:'PCA 表示', graph:'邻居图'};
const catalogFileFormats = [
  {suffixes:['.fastq.gz','.fq.gz'], inputs:['reads'],
    hint:'提供同一捕获的 R1 和 R2。可识别 10x 文件名、样本名_R1/R2 和公开读段号_1/2。'},
  {suffixes:['.fq','.fastq'], inputs:[],
    hint:'读段入口使用 gzip 压缩的成对 FASTQ，扩展名为 .fastq.gz 或 .fq.gz。'},
  {suffixes:['.fa','.fas','.fna','.fasta','.gtf'], inputs:['reference']},
  {suffixes:['.fa.gz','.fas.gz','.fna.gz','.fasta.gz','.gtf.gz'], inputs:['reference'],
    hint:'构建参考可直接读取 gzip 压缩的 FASTA 与 GTF，请选择同一组装的两个文件。'},
  {suffixes:['.mtx','.mtx.gz'], words:['mex'], actions:['call','ambient','qc','merge','compare_gene_ids'],
    hint:'10x MEX 输入需要完整矩阵目录，包括 matrix.mtx、barcodes.tsv 和 features.tsv（或 genes.tsv），可使用对应的 .gz 文件。'},
  {suffixes:['.h5'], actions:['call','ambient','qc','merge','compare_gene_ids'], hint:'此处使用 10x 基因表达计数 H5。'},
  {suffixes:['.h5ad'], words:['h5ad'], inputs:['counts','expression','pca','graph']}
];
const catalogFilter = {text:'', input:''};

function normalizeToolSearch(value){
  return value.normalize('NFKC').toLowerCase().trim();
}
function catalogFileQuery(word){
  return catalogFileFormats.find(format=>format.words?.includes(word)||format.suffixes.some(suffix=>word.endsWith(suffix)));
}
function catalogMatches(tool, words){
  const description=toolDescriptions[tool.action];
  if(catalogFilter.input && !description?.data.includes(catalogFilter.input))return false;
  const searchable=[tool.title,tool.engine,tool.action,description?.input,description?.output,description?.terms,
    ...(description?.data||[]).map(id=>catalogInputs[id])].filter(Boolean).join(' ');
  const text=normalizeToolSearch(searchable);
  return words.every(word=>{
    const format=catalogFileQuery(word);
    if(!format)return text.includes(word);
    if(format.actions)return format.actions.includes(tool.action);
    return description?.data.some(input=>format.inputs.includes(input));
  });
}
function catalogTile(tool,title=tool.title){
  const desc=toolDescriptions[tool.action];
  const id='tile-'+e(tool.action);
  const details=[...(desc?[id+'-in',id+'-out']:[]),...(tool.engine?[id+'-engine']:[])];
  return '<a class="tool-tile" href="'+e(toolHref(tool.action))+'" data-tool="'+e(tool.action)+'" aria-labelledby="'+id+'-title"'+
    (details.length?' aria-describedby="'+details.join(' ')+'"':'')+'><span class="tile-title"><strong id="'+id+'-title">'+e(title)+'</strong>'+icon('right')+'</span>'+
    (desc?'<span class="tile-io" id="'+id+'-in"><span>输入</span>'+e(desc.input)+'</span><span class="tile-io" id="'+id+'-out"><span>输出</span>'+e(desc.output)+'</span>':'')+
    (tool.engine?'<small id="'+id+'-engine">'+e(tool.engine)+'</small>':'')+'</a>';
}
function showCatalogMatches(){
  const host=q('#catalogResults');
  if(!host)return;
  const words=normalizeToolSearch(catalogFilter.text).split(/\s+/).filter(Boolean);
  const tools=toolsInCatalog();
  const found=tools.filter(t=>catalogMatches(t,words));
  const searching=!!(words.length||catalogFilter.input);
  const groups=searching?workflows().map(flow=>{
    const members=toolsForFlow(flow,found);
    if(!members.length)return '';
    return '<section class="tool-family"><h2><a href="'+e(flowHref(flow.id))+'" data-flow="'+e(flow.id)+'">'+e(flow.title)+'</a></h2><div class="tool-tiles">'+members.map(tool=>catalogTile(tool)).join('')+'</div></section>';
  }):[];
  const hints=[...new Set(words.map(word=>catalogFileQuery(word)?.hint).filter(Boolean))];
  host.innerHTML=hints.map(hint=>'<p class="catalog-format-help">'+e(hint)+'</p>').join('')+
    (searching&&!found.length?'<div class="catalog-empty"><strong>没有匹配的工具</strong><p>试试方法名称、输入格式，或清除当前筛选。</p></div>':groups.join(''));
  q('#catalogCount').textContent=searching?'显示 '+found.length+' / '+tools.length+' 项工具':'共 '+tools.length+' 项工具';
  q('#catalogReset').hidden=!catalogFilter.text&&!catalogFilter.input;
}
function flowTiles(){
  const tools=toolsInCatalog();
  return '<nav class="flow-grid" aria-label="四个主流程">'+workflows().map(flow=>{
    const guide=flowGuides[flow.id];
    return '<a class="flow-tile" data-flow="'+e(flow.id)+'" href="'+e(flowHref(flow.id))+'"><span class="flow-heading">'+
      icon(guide.icon)+'<strong>'+e(flow.title)+'</strong>'+icon('right')+'</span><span class="flow-input"><span>输入</span>'+e(guide.inputs)+'</span>'+
      '<span class="flow-output"><span>输出</span>'+e(guide.outputs)+'</span><small>'+toolsForFlow(flow,tools).length+' 项工具</small></a>';
  }).join('')+'</nav>';
}
function renderFlow(){
  const flow=workflows().find(row=>row.id===S.flow);
  const guide=flowGuides[flow.id],tools=toolsForFlow(flow);
  const finishHint=flow.id==='structure'?'<p class="flow-note">'+icon('info')+
    '需要一个同时含坐标和分群的对象时，先运行 UMAP，再进入 Leiden，点击“从项目结果选择”，选用这次 UMAP 任务生成的 H5AD。</p>':'';
  const groups=flow.id==='qc'?[
    ['矩阵输入与准备',tools.filter(t=>Object.hasOwn(qcPreparation,t.action))],
    ['液滴与清洗工具',tools.filter(t=>!Object.hasOwn(qcPreparation,t.action))]
  ]:[['选择工具',tools]];
  const sections=groups.filter(([,members])=>members.length).map(([title,members])=>
    '<section class="tool-family"><h2>'+e(title)+'</h2><div class="tool-tiles">'+members.map(t=>
      catalogTile(t,flow.id==='qc'?qcPreparation[t.action]||t.title:t.title)).join('')+'</div></section>').join('');
  $main.innerHTML=hero(flow.title,guide.summary,btn('新建项目','new-project','plus'))+
    '<div class="flow-content" id="catalogResults">'+sections+finishHint+'</div>';
}
function renderCatalog(){
  $main.innerHTML=hero('上游分析工作台','从手头的数据进入任一流程。在工具页选择文件或项目已有结果，核对参数后执行。',
      '<button type="button" class="btn" id="catalogShowAssets">'+icon('database')+'环境与参考</button>'+btn('新建项目','new-project','plus','primary'))+
    (S.error?banner(S.error,true):'')+flowTiles()+
    '<div class="catalog-matchbar"><a class="btn" data-tool="joint" href="'+e(toolHref('joint'))+'">'+icon('layers')+'多步骤联合运行</a><span>从 FASTQ、计数矩阵或质控检查点一次运行至所选终点。</span></div>'+
    '<div class="catalog-find" role="search" aria-label="筛选分析工具"><label for="catalogSearch">跨流程查找工具<span class="catalog-search-box">'+icon('zoom')+
    '<input type="search" id="catalogSearch" placeholder="工具、方法或关键词，如 Leiden、去污染" autocomplete="off"></span></label>'+
    '<label for="catalogInput">我已有的数据<select id="catalogInput">'+options([['','全部输入类型'],...Object.entries(catalogInputs)],catalogFilter.input)+'</select></label></div>'+
    '<div class="catalog-matchbar"><span id="catalogCount" role="status" aria-live="polite"></span><button type="button" id="catalogReset" class="text-btn" hidden>清除筛选</button></div>'+
    '<div id="catalogResults"></div>'+catalogReferenceDetails();
  const search=q('#catalogSearch'), data=q('#catalogInput');
  search.value=catalogFilter.text;
  function update(){
    catalogFilter.text=search.value;
    catalogFilter.input=data.value;
    showCatalogMatches();
    syncRoute(true);
  }
  search.addEventListener('input',update);
  data.addEventListener('change',update);
  q('#catalogReset').addEventListener('click',()=>{search.value='';data.value='';update();search.focus()});
  q('#catalogShowAssets').addEventListener('click',()=>{
    const details=q('#catalogAssets');details.open=true;
    const control=details.querySelector('summary');control.focus();control.scrollIntoView({block:'start'});
  });
  showCatalogMatches();
}
