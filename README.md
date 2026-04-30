## 流程内容如下：

### 1：基础分析
包含：**数据预处理，数据质控与过滤，序列比对，变异检测。**
- 在 `HTS_multiomics.nf` 中：使用 `cutadapt` 实现数据预处理；使用 `run_fastp` 实现数据质控与过滤；使用 `mapping` 和 `merge_sort_bam` 完成序列比对；最后通过分染色体并行调用 `deepvariant` 进行高精度的变异检测。

### 2：高级分析
- **变异功能注释**:  `anno_vcf` (VEP/SnpEff)。
