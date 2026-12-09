# plant-bench v4：全液滴上游与批次整合

## 冻结范围与证据边界

协议为 `docs/Bench-v4上游与批次整合协议.md`，结构化清单为 `benchmarks/plant-bench-v4.json`，运行入口为 `python -B -m benchmarks.run_plant_bench_v4`。v4 是历史曝光数据上的新物种与新分析层级开发回归，不称新盲态验证。

大豆输入为 GSM7065811 / Nodule 2 的 1,883,871 液滴 × 57,147 基因，35,712,040 个非零坐标、48,565,100 UMI。Denyer WT 输入为 4,727 细胞 × 27,629 基因、139,272,438 UMI，后缀 `-1` 和 `-2` 分别登记为 `dc1`、`dc2` 两个物理捕获，分别有 2,367、2,360 个细胞，条件均为 WT。GSM3511858/dc1 与 GSM3511859/dc2 的来源、整数计数和作者标签缺失边界已在 [R006 来源复核](012-学术议会与持续评测/round-006/biology/双研究来源与身份准入.md) 中确认。

大豆原文为 [Cervantes-Pérez et al., 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11369782/)。原文根瘤图谱为 7,830 核、11 簇，但没有逐条码作者键；v4 不计算 ARI、F1 或身份准确率。感染细胞 4 个空间标记、未感染细胞 2 个空间标记及 NAC039/NAC018 等衰老相关基因均已逐一对照原文，只用于群级描述性召回。成熟与衰老亚群不被当作已证明的连续发育轨迹。

## 改前反例与兼容性修复

首次大豆任务 `4c91acce07a546dd` 在 SoupX 临时分组阶段失败。`run.log` 显示 Scanpy 对大规模近邻结果调用 `getnnz`，而当前 PyNNDescent 返回 `csr_array`：`'csr_array' object has no attribute 'getnnz'`。此前 QC 的同类问题位于 `capture_metrics`，已将逐细胞非零基因数改为稀疏矩阵通用的布尔求和，并加入 `csr_array` 回归测试。

临时分组改用工作台主流程已有的大规模完整近邻图实现，统一产生 Scanpy 兼容的 `csr_matrix`，不改变邻居数、Leiden 分辨率或随机种子。修复后用同一真实过滤矩阵的 64,534 个候选条码和 2,000 个 HVG 独立复跑，成功生成 `provisional_groups.tsv`；随后正式任务的大规模图阶段用时 51.250 秒并进入 SoupX。小样本回归同时覆盖 `tests/test_ambient.py` 和既有图、QC 测试。

## EmptyDrops 实际分母

原始 MEX 已用 gzip 流式逐坐标独立复算：57,147 基因、1,883,871 液滴、声明与实测均为 35,712,040 个非零坐标，整数总和为 48,565,100，断言通过（`validation/plant-bench-v4/input-audit.json`）。

首个成功 EmptyDrops 回执记录 `lower=100`、`FDR=0.01`、`niters=10000`、`seed=42`。1,883,871 个液滴中 74,957 个达到 `total >= 100`，64,534 个通过 EmptyDrops；候选含 42,790,688 UMI。候选 UMI 的最小值、中位数和最大值分别为 102、509、32,566；34,958 个候选达到 500 UMI，5,311 个达到 1,000 UMI。该调用集合与作者最终 7,830 核不是同一筛选层级，不能把数量差异写成细胞调用准确率或错误率。任务 `a304d5cdc7ff4b0e` 与 `fef0d6cf66af4084` 的完整 `droplet_calls.tsv` 逐字节一致，SHA-256 为 `7dfa106e3c9a5d378d61787a8a6464ab47749033e13434089542f6430161c262`（`validation/plant-bench-v4/emptydrops-reproducibility.json`）。

## SoupX 高污染诊断与回退决定

正式任务 `2cb292832c9b4578` 的 SoupX 日志记录 2,398 个 TF-IDF 候选、1,513 个独立 rho 估计和全局 rho=0.61，随后按高污染保护规则终止。独立诊断在相同矩阵、分组和随机种子下使用 `forceAccept=TRUE` 仅为读取后验，不生成或采用校正矩阵：rho=0.614，FWHM 为 0.295–0.8。`validation/plant-bench-v4/soupx-diagnostic/auto-est-cont.png` 显示单一宽高峰，没有作者建议中可供选择的较低第二峰。SoupX 作者对类似高估计的建议也是先检查后验和标记，而非直接强制接受（[SoupX issue 60](https://github.com/constantAmateur/SoupX/issues/60)）。

因此 v4 不采用 61% 校正，不把该值解释为实验真实污染率。执行勘误新增同项目原始计数回退，成功分析只使用 `counts`，预期最终为 5 个成功任务加 1 个诊断失败。回退不是隐藏失败：失败任务、run.log、后验图及本说明均保留，科研报告备注明确未使用 SoupX 校正层。

最终运行再次由 `06acdcae9b2842d8` 记录同一高污染失败，运行器只在该明确错误下触发回退。回退任务 `fef0d6cf66af4084` 的实际请求已核对：`cell_calling=emptydrops`、`ambient_mode=off`、`analysis_layer=counts`、`min_counts=min_genes=1`、`doublet_mode=report`、`integration=none`、`seed=42`，其余聚类参数未为通过测试而调整。

## 大规模 Scrublet int32 兼容性

回退主分析最初成功，但 64,534 个条码全部为 `unassessed`，摘要原因是 `high is out of bounds for int32`。独立 traceback 定位到 Scanpy/Scrublet 在无放回细胞对采样时把 `n_obs²` 交给 int32 随机整数接口；64,534² 超出其上限，并非生物学上无双细胞。

`backend/qc.py` 现仅在细胞对总体超过 int32 时使用内存有界的 int64 拒绝采样，保持唯一有序细胞对、原随机种子和其余 Scrublet 参数，调用后恢复原第三方函数。`tests/test_scrublet_large.py` 检查采样唯一性、范围、dtype 和可复现性。真实 64,534 细胞复测在约 38 秒内取得 64,534 个有限分数，状态为 `scored`，阈值 0.648841500060404，自动预测 0 个双细胞、其余全部为 singlet。零预测只是该阈值下的模型输出，不是“数据无双细胞”的独立证明；双细胞仍按报告模式交付。加入该修复后的全量回归为 166 项全部通过。

最终回退任务 `37d7943fe1de49a3` 的正式 QC 表进一步确认：64,534 个候选中 63 个被其他 QC 规则剔除且未受评，实际受评的 64,471 个条码全部具有限分数并标为 singlet；保留细胞也是 64,471。验收因此以 64,471 为最终受评分母，不把独立全候选探针的 64,534 混入正式 QC 口径。

## 最终任务与科学结果

`validation/plant-bench-v4/results.json` 登记 6 个实际任务：5 个成功、1 个预期 SoupX 诊断失败，意外失败、非终态、缺任务和缺文件均为 0。最终成功任务为大豆回退分析 `37d7943fe1de49a3`、大豆标记 `61bb33f8450d4c52`、Denyer 未整合分析 `4586d4d3c056449f`、Harmony 分析 `8d4e661cf1904b2a` 及其标记 `702899b7dc4b4016`；预期失败为 `a304d5cdc7ff4b0e`。结果文件由 `validation/plant-bench-v4/finalize_results.py` 按这些真实回执重建，未重跑或替换科学产物。

大豆最终对象为 64,471 细胞 × 57,147 基因，30,708,766 个非零坐标、42,781,483 UMI；独立回读确认计数有限、非负且为整数，细胞与基因轴唯一。Leiden 为 6 群，0.5 与 1.0 分辨率 ARI 为 0.146695899582644，换种子 ARI 为 0.34447367791882083，提示分区稳定性有限，细群身份仍须研究者审核。

Denyer 未整合与 Harmony 均保留全部 4,727 细胞、27,629 基因和 14 群。dc1/dc2 的 Scrublet 受评数分别为 2,367/2,360，预测双细胞分别为 2/3，均只报告不剔除。Harmony 前批次混合为 0.4081658557224455，后为 0.48816021437134194；条件一致性前后均为 1.0，邻域保留为 0.8033989140399126。该结果只说明局部批次混合增加及结构保留程度，不能据此宣称身份更准确或处理效应更可靠。

## 标记 ID 假阴性与完整排名

直接使用 Ensembl 风格面板时，10 个基因均不在 RefSeq 矩阵轴上，属于命名空间假阴性。新增 `resources/markers/soybean-nodule-literature-refseq-v1.json` 后，10 个位点全部确认存在。top-50 的 infected、uninfected、senescing 召回仍全为 0，原样保留；但 60 个群–基因组合在完整 Wilcoxon 表中均有排名，不能据此写成文献标记不表达。

完整诊断见 `validation/plant-bench-v4/soy-marker-panel-diagnostics.tsv` 及结果 JSON。代表性证据包括：群 2 的 `GLYMA_18G180800` 排名 989、logFC 3.8776、群内/外检出比例 0.6475/0.1029；群 5 的 `GLYMA_01G164600` 排名 1756、logFC 3.6067、检出比例 0.2076/0.0070，`GLYMA_15G210100` 排名 1817、logFC 3.5774、检出比例 0.4704/0.0231；群 4 的 `GLYMA_06G002000` 排名 6918、logFC 2.1378、检出比例 0.0892/0.0159。它们只支持相应群的文献一致性线索，不是自动身份签收。

数值型群号还在首次结果写入时暴露 NumPy `int64` JSON 序列化错误；通用 `marker_score` 和 `marker_diagnostics` 现统一把群号转为字符串，并以数值群测试覆盖。该错误不影响已完成的计算、图表或报告。

## 报告、归档、复跑与回归

- 结构化结果验收 `tests/plant_bench_v4_result_acceptance.py` 通过，覆盖任务分母、计数、双细胞、标记完整诊断及 Harmony 前后指标。
- `tests/plant_bench_v4_acceptance.py` 的真实 GUI 多选生成通过，页面错误为 0，390px 无横向溢出；大豆和 Denyer 离线报告图像均正常，外部请求均为 0。
- 大豆项目 ZIP 为 193 条目/192 个清单文件，Denyer 为 169/168；两者全部 SHA-256 匹配，均含任务回执、方法、完整报告及输入输出清单。
- Denyer 标记按 `backend/replay_run.py` 复跑，原表与复跑表逐字节一致，SHA-256 均为 `6719c8b70f7c8d86e5df06e6d20c1c1a8c62ea4a7e2cf4fd6aac6c344793e258`。
- 最终全量单位回归为 166 项全部通过。

大豆自动报告为 `reports/d92620a2348f47ec/report.html`，Denyer 自动报告为 `reports/160eb7b20a944761/report.html`；Denyer GUI 多选验收另生成 `reports/a3568ba16240444f/report.html`。所有报告均保留实际参数、环境、警告和来源指纹，不把研究者备注当作自动科学结论。
