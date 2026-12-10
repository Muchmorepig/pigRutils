# pigRutils 自定义 GO 富集背景

此补丁针对 pigRutils 的 `main` 分支。修改前的
`R/go_analysis_clusterProfiler.R` Git blob 为
`320a6679e16788617432f0f649bf66048aef6d0d`。

在已有 pigRutils checkout 中检查和应用补丁：

```bash
git apply --check /path/to/pigRutils-go-universe.patch
git apply /path/to/pigRutils-go-universe.patch
```

## 参数和返回值

- `pGO(..., universe = ids)` 接受该次分析中有机会进入目标集的完整 ID 向量。
  `universe = NULL` 使用 `enrichGO()` 的默认背景。
- `batch_GO(..., universe = ids)` 为每组共享同一个背景。
  传入命名列表可以为每组设置独立背景。名称必须与 `gene_lists` 完全一致，
  顺序可以不同。显式的 `NULL` 列表项使用默认背景。
- 省略 `keyType` 时，有 `GID` 的库默认使用 `GID`，其他库沿用 `SYMBOL`。
  拟南芥位点 ID 可显式使用 `keyType = "TAIR"`。
  如目标为 `TXNAME`、背景为 `GID`，指定
  `keyType = "TXNAME", universe_keyType = "GID"`。反向混用也支持。
- 映射先去除空值和重复输入，再将多个转录本归并为一个基因。单个输入 ID
  若映射到多个分析 ID，会报错。已映射的目标基因必须在自定义背景中，
  即使该目标在当前本体没有 GO 注释也一样。
- ID 匹配率以清洗后唯一输入 ID 为分母。GO 覆盖率以映射后唯一分析基因为分母，
  以指定本体中具有 `GOALL` 注释的基因为分子。分母为零时返回 `NA`。
  `unmapped_ids` 列出未匹配的唯一输入。自定义背景中没有当前本体注释的基因
  会从交给 `enrichGO()` 的背景中剔除。实际统计分母可查看
  `result@universe` 和结果表的 `BgRatio`。
- 默认返回 `enrichResult` 或 `NULL`，成功对象附带 `go_diagnostics` 属性。
  `return_diagnostics = TRUE` 返回 `list(result, diagnostics)`，无富集对象时
  也可检查覆盖率。未提供自定义背景时，`diagnostics$universe` 为 `NULL`。

## 地钱分析示例

以下变量是你的分析表格。所有 ID 应和 MpTak v7.1r2 的注释对应。富集前先确定
哪些基因有机会进入目标集，再定义显著性和方向。

```r
library(pigRutils)
db <- org.Mp.tak.db::org.Mp.tak.db

# Bulk RNA-seq。以 DESeq2 对一次对比的结果表为例。
# 若用 padj 筛选，背景包含这一次对比中具有有限 padj 的基因。
# 上调、下调可以共享该背景。
bulk_eligible <- subset(bulk_de, is.finite(padj) & is.finite(log2FoldChange))
bulk_up <- with(bulk_eligible, gene_id[padj < 0.05 & log2FoldChange > 1])
bulk_go <- pGO(bulk_up, db, universe = bulk_eligible$gene_id,
              return_diagnostics = TRUE)

# ATAC-seq。peak_gene 是本次模块分析的候选 peak 用同一规则得到的关联表。
# 用参与模块划分的所有 peak 对应的基因做背景，例如已去除雌雄差异 peak
# 的发育轨迹分析就用去除后的 peak 集。多 peak 关联同一基因只计一次。
atac_links <- subset(peak_gene, peak_id %in% eligible_peak_ids)
atac_targets <- lapply(module_peaks, function(ids) {
    atac_links$gene_id[atac_links$peak_id %in% ids]
})
atac_go <- batch_GO(atac_targets, db, universe = atac_links$gene_id,
                   return_diagnostics = TRUE)

# 单细胞 marker。tested_by_cluster 来自每次比较经过表达过滤后实际有资格
# 参与 marker 检验的基因，包含显著和不显著结果。只导出的显著 marker 表
# 无法重构背景。对各 cluster 使用不同的检测率过滤时应各自提供背景。
marker_go <- batch_GO(markers_by_cluster, db, universe = tested_by_cluster,
                     keyType = "GID", return_diagnostics = TRUE)

bulk_go$diagnostics$target
bulk_go$diagnostics$universe
if (!is.null(bulk_go$result)) as.data.frame(bulk_go$result)
```

如果目标来自三代数据的转录本级 marker，而背景已经整理为基因 ID：

```r
isoform_go <- pGO(marker_txnames, db, keyType = "TXNAME",
                 universe = eligible_gene_ids, universe_keyType = "GID",
                 return_diagnostics = TRUE)
```

新版 OrgDb 的 `TXNAME` 只覆盖库中已有的转录本。TAMA/SQANTI3 生成的
`G1.1` 等新 ID 应先用你的匹配表关联到标准 `GID`。多个异构体会汇总到
基因层级，完全无法关联的 ID 可在诊断中追踪。

## 回归测试

在 pigRutils 根目录安装好其 R 依赖及 `testthat` 后运行：

```bash
Rscript -e 'source("R/go_analysis_clusterProfiler.R"); testthat::test_file("tests/testthat/test-go-universe.R", stop_on_failure = TRUE)'
```

测试覆盖批次背景按名称匹配、地钱 GID/TXNAME 双向输入场景、基因去重、覆盖率、
背景缺失错误，以及拟南芥自定义背景和直接 `enrichGO()` 调用的结果一致性。
地钱和拟南芥的集成测试分别需要 `org.Mp.tak.db` 7.1.2 和 `org.At.tair.db`。
缺相应 OrgDb 时该组会跳过。

已在 R 4.5.3、clusterProfiler 4.18.4、AnnotationDbi 1.72.0 和
testthat 3.3.2 下使用真实的 org.Mp.tak.db 7.1.2 与 org.At.tair.db 3.22.0
运行回归测试。4 组测试的 29 项断言全部通过，无失败、警告或跳过。
地钱测试将 TXNAME 目标集配合 GID 背景得到的富集结果，与直接用 GID
调用 `clusterProfiler::enrichGO()` 并应用同样的简化处理所得结果比较，
检查返回的富集表和有效背景。测试基因集取自数据库注释。

- [pigRutils 原始源码](https://github.com/Muchmorepig/pigRutils/blob/main/R/go_analysis_clusterProfiler.R)
- [org.Mp.tak.db 7.1.2 安装及键类型](https://github.com/Muchmorepig/Mpoly_Tak_orgDB/blob/main/README.md)
