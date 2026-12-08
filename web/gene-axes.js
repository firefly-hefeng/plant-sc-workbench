function geneComparisonSettings(){
  const sources=S.boot.reference_assets?.gene_axes||[];
  const choice=param('annotation_id','');
  const choices=[['','请选择对照注释'],...sources.map(r=>[r.id,r.label+' · '+r.release]),['custom','上传或选择本机 GTF']];
  const selector='<label class="field full">对照基因注释<select data-param="annotation_id" data-kind="select">'+options(choices,choice)+'</select></label>';
  const selected=sources.find(r=>r.id===choice);
  const details=selected?'<p class="hint">'+e(selected.accession+' · '+selected.assembly+' · '+nfmt(selected.exon_genes)+' 个外显子基因')+'</p>':'';
  const source=choice==='custom'?auxField('对照 GTF','comparison_gtf','普通或 gzip 压缩的 GTF'):'';
  const run=btn('核对基因 ID','compare-gene-ids','compare','primary');
  return card('对照注释','database','<div class="fields">'+selector+source+'</div>'+details+'<div class="actions">'+run+'</div><div id="qcPreview">'+geneComparisonResult()+'</div>')+geneCrosswalkDownloads();
}

function geneCrosswalkDownloads(){
  const rows=S.boot.reference_assets?.gene_id_crosswalks||[];
  if(!rows.length)return '';
  const tables=rows.map(row=>{
    const name='<h3>'+e(row.label)+'</h3>';
    if(!row.available)return name+'<p class="hint">文件暂不可用。'+e(row.error)+'</p>';
    const counts=row.row_status_counts;
    const link=(url,label)=>'<a href="'+e(url)+'" target="_blank" rel="noopener noreferrer">'+e(label)+'</a>';
    return name+'<p>'+e(row.cultivar+' · '+row.assembly+' · '+row.namespaces.join(' / '))+'</p>'+
      '<p>'+nfmt(row.rap_gene_ids)+' 个 RAP 基因座，'+nfmt(row.msu_gene_ids)+' 个 MSU 基因座。两份来源均双向唯一的有 '+nfmt(counts.reciprocal_unique)+' 对，可据此换号。</p>'+
      '<p class="hint">'+nfmt(counts.ambiguous)+' 条歧义候选关系需要人工核对。另有 '+nfmt(counts.no_published_partner)+' 个 RAP 基因座在发表表中未列对应编号。查无记录表示资料未覆盖。矩阵核对仍使用输入中的原始 ID。</p>'+
      '<div class="actions"><a class="btn" href="'+e(row.download_url)+'" download="'+e(row.file)+'">下载 '+e(row.label)+'（TSV.gz）</a></div>'+
      '<details><summary>来源、许可及文件指纹</summary><p>'+e(row.source)+' '+e(row.source_version)+'</p>'+
      '<p>'+e(row.adaptation)+' 发表表使用转录本外显子重叠判定关系，两套注释的坐标可能不同。</p>'+
      '<p>'+link(row.publication,'论文')+' · '+link(row.published_table,'发表附表')+' · '+link(row.independent_check,'RAP-DB 独立对照')+' · '+
      link(row.license_url,row.license)+' · '+e(row.attribution)+'</p><dl><dt>下载文件 SHA-256</dt><dd><code>'+e(row.compressed_sha256)+'</code></dd>'+
      '<dt>展开表 SHA-256</dt><dd><code>'+e(row.table_sha256)+'</code></dd></dl></details>';
  });
  return card('基因编号对照表','database',tables.join(''));
}

function geneComparisonResult(){
  const result=S.preview;
  if(result?.schema!=='plant-sc-workbench/gene-id-comparison-v1')return '';
  const header=['捕获','矩阵唯一 ID','参考唯一 ID','相同 ID','仅矩阵','仅参考','矩阵重复行'];
  const table=result.libraries.map(r=>'<tr><th scope="row">'+e(r.id)+'</th>'+
    [r.matrix_genes,r.reference_genes,r.matched,r.matrix_only,r.reference_only,r.duplicate_rows].map(v=>'<td>'+e(nfmt(v))+'</td>').join('')+'</tr>').join('');
  return '<h3>基因 ID 核对结果</h3><div class="scroll" tabindex="0" role="region" aria-label="逐捕获基因 ID 核对"><table class="table"><caption>'+
    e(result.reference.label+' · '+(result.reference.release||'自带 GTF'))+'</caption><thead><tr>'+
    header.map(v=>'<th scope="col">'+v+'</th>').join('')+'</tr></thead><tbody>'+table+'</tbody></table></div>'+
    '<p class="hint">按表达特征 ID 精确匹配，保留大小写和版本号。集合相同的矩阵仍需按 ID 对齐行序。</p>'+btn('下载核对报告','download-gene-comparison','install');
}

async function compareGeneIDs(){
  validateInputSave();
  if(pendingSource())throw Error(pendingSource().message);
  const choice=param('annotation_id','');
  if(!choice)throw Error('请选择对照基因注释。');
  const source=choice==='custom'?{comparison_gtf:String(param('comparison_gtf','')).trim()}:{annotation_id:choice};
  if(choice==='custom'&&!source.comparison_gtf)throw Error('请提供对照 GTF。');
  const libs=stageLibraries();
  if(!libs.length)throw Error('请选择至少一个计数矩阵。');
  const pid=S.project.id,seq=++nextQC,view=sourceViewRevision;
  const result=await api('/api/compare-gene-ids',{libraries:scientificLibraries(libs).map(l=>({id:l.id,path:l.path,kind:l.kind})),...source});
  if(seq!==nextQC||view!==sourceViewRevision||S.project?.id!==pid||S.tool!=='compare_gene_ids')return;
  S.preview=result;render();announce('已核对 '+result.libraries.length+' 个捕获。');
}

function downloadGeneComparison(){
  if(S.preview?.schema!=='plant-sc-workbench/gene-id-comparison-v1')return;
  const blob=new Blob([JSON.stringify(S.preview,null,2)+'\n'],{type:'application/json'});
  const url=URL.createObjectURL(blob),link=document.createElement('a');
  link.href=url;link.download='gene-id-comparison.json';link.click();
  setTimeout(()=>URL.revokeObjectURL(url),1000);
}
