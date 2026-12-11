# plant-bench v4：全液滴上游与真实批次整合冻结协议

## 目标与证据边界

v4 增加此前未覆盖的 EmptyDrops、SoupX、双细胞报告和 Harmony 诊断，不修改 v1–v3 的默认参数或结论。大豆与 Denyer 均有历史曝光，结果称新增物种/层级的开发回归，不称新盲态验证。

## 场景

| 场景 | 真实输入与作者证据 | 允许评价 |
|---|---|---|
| 大豆成熟根瘤 snRNA | GSM7065811 / Nodule 2；1,883,871 液滴 × 57,147 基因、35,712,040 非零坐标、48,565,100 UMI；[论文](https://doi.org/10.1016/j.xplc.2024.100984) | EmptyDrops、QC、Scrublet 报告、SoupX、Leiden、空间标记和科研报告 |
| Denyer WT 两重复 scRNA | GSE123818 WT；4,727 细胞 × 27,629 基因、139,272,438 UMI；后缀 `-1`/`-2` 为两个真实捕获 | 同条件 PCA 与 Harmony、局部批次混合、条件一致性、邻域保留和标记 |

大豆作者提供根瘤 7,830 核、11 簇和空间验证标记，但这不是逐条码真值，不能用于 ARI/F1。RIM、感染、未感染和衰老相关基因只支持群级证据。大豆细胞器参考不可测。Denyer 没有逐细胞作者身份键，只评价结构与诊断，不虚构身份准确率或轨迹方向。

## 冻结任务

新计算共 5 项：大豆完整上游、大豆标记、Denyer 未整合上游、Denyer Harmony 上游、Denyer Harmony 标记。科研报告按项目分别生成，不跨项目混合。

- 大豆：`cell_calling=emptydrops`、`ambient_mode=soupx`、`doublet_mode=report`、`integration=none`、`min_counts=min_genes=1`。保留原始整数与校正层、rho、调用分母和双细胞评分。
- Denyer：两个物理捕获均登记 `sample=condition=WT`、`batch=dc1/dc2`，分别运行 integration none 和 harmony。要求各批次覆盖同一条件，禁止把混合提高直接当作生物学正确。
- Harmony 报告 before/after 的批次混合、条件一致性和邻域保留；不预设必须降低混合，不以过度整合换取高分。
- 标记：完整 Wilcoxon、效应量和检出比例。大豆空间面板只作描述性召回，不声称自动身份准确率。
- 报告：保留所有失败分母、未评价项、UMI/参数/环境/来源指纹和图表预览。

任何 EmptyDrops、ambient、doublets、Harmony 或身份结论没有真值时，只写诊断，不写准确率。根瘤成熟和衰老亚群不构成已证明的连续发育轨迹，不纳入轨迹评分。

## 执行勘误：大豆 SoupX 高污染估计

首次正式执行中，SoupX 1.6.2 使用 2,398 个 TF-IDF 候选、1,513 个独立 rho 估计得到全局 rho=0.61，并按自身高污染保护规则终止。独立诊断复跑得到 rho=0.614，FWHM 为 0.295–0.8；后验为单一宽高峰，没有可据以选择较低峰的证据。因此不使用 `forceAccept=TRUE`，不把 61% 当作已验证的真实污染率，也不交付该校正矩阵。

为保留可复核的科学交付，新增一项原始计数回退：大豆仍使用相同 EmptyDrops 调用、QC、双细胞报告和 Leiden 参数，但 `ambient_mode=off`，明确不使用 SoupX 校正层。最终登记为 6 个实际任务，其中 5 个应成功、1 个为预期诊断失败；失败日志和独立后验诊断图保留在本机验证目录。大豆通用评分输出中的 `author_cells` 更名为 `group_cells`，避免把预测群大小误写为作者逐细胞标签。

大规模 Scrublet 另有工程兼容性勘误：`n_obs²` 超出 int32 时改用内存有界的 int64 唯一细胞对采样，保持种子、预期双细胞率、近邻实现和其他科学参数不变。自动预测数只按实际阈值报告；即使为零，也不得表述为已经证明不存在双细胞。

## 执行勘误：大豆标记 ID 与完整排名

原空间面板采用 Ensembl 风格的 `Glyma.xxGxxxxxx`，而本任务 RefSeq 矩阵采用 `GLYMA_xxGxxxxxx`。直接比较会产生“基因不存在”的假阴性，因此新增 `resources/markers/soybean-nodule-literature-refseq-v1.json`，保留原面板、DOI 和确定性 ID 转换，10 个源位点均逐一核对在矩阵中存在。

top-50 召回为零必须原样保留，同时用 `marker_diagnostics` 交付 60 个群–基因组合的完整排名、效应量和检出比例；不得仅凭 top-50 零命中写成文献标记无表达或生物学阴性。数值型 Leiden 群号在评分输出中统一转为字符串，避免 NumPy `int64` 阻断 JSON 结果写入。

## 执行勘误：Denyer 样本字段、MEX 闭环与参数登记

历史 baseline `4586d4d3c056449f` 与 Harmony `8d4e661cf1904b2a` 的实际请求把 `dc1/dc2` 同时写入 `sample` 和 `batch`，不符合本协议 `sample=condition=WT` 的冻结设计。历史混合诊断主要使用 `condition=WT`，因此不据此撤回已有混合数值；但任何样本级统计或独立重复解释必须追溯此项字段错误。新运行统一改为 `sample=WT`，仅 `capture/batch` 使用 `dc1/dc2`，历史请求原样保留，不回写。`validation/plant-bench-v4-statistical-errata/` 的独立 attempt 已按此字段完成 5 个成功任务和 1 个预期 SoupX 失败，Harmony 数值与历史一致；大豆原始计数为 64,471 核，MEX 总量、两个项目 ZIP 和 markers 核心产物复跑均通过。

新运行还在提交前流式核对大豆三份 MEX 的维度、非零坐标和整数 UMI，并分别记录来源与暂存文件的 SHA-256；暂存文件与来源不符时拒绝复用。分析任务显式提交 `seed=42` 和主分辨率 0.5，结果同时登记协议、runner 依赖及工作树 dirty 状态。新的计算使用独立 attempt 目录，不覆盖历史 `results.json`。
