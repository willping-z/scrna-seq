# 单细胞学习笔记（小鼠脑 + 脾脏）

边跑边记。每完成一个阶段就回来对照。

## 0.1 为什么在集群上跑？

单细胞矩阵大、Scanpy/UMAP/Leiden 吃 CPU 与内存。登录节点适合编辑与提交；真正计算用 SLURM：

```bash
bash scripts/slurm/submit_all.sh
```

看 `logs/slurm/*.out` 是否报错。分区默认 `cpu`（与仓库其他作业一致）。

## 0. 这套分析在干什么？

单细胞 RNA-seq 把「组织平均表达」拆成「每个细胞的表达向量」。流程目标通常是：

1. **去掉垃圾细胞**（空液滴、死细胞、双细胞）  
2. **把文库深度差异压平**（归一化）  
3. **找到细胞类型结构**（降维 + 聚类）  
4. **给簇起生物学名字**（marker / 先验知识）  
5. **问更细的问题**（DE、轨迹、细胞通讯……）

本项目用 **Scanpy + AnnData**：`.X` 是矩阵，`.obs` 是细胞表，`.var` 是基因表。

## 1. 原始数据长什么样？

- **10x mtx/h5**：基因 × 细胞（或细胞 × 基因）稀疏计数矩阵 + barcodes + features  
- **关键**：分析前确认 `.X` 是 **raw counts**（非负整数），并复制一份到 `layers['counts']`，后面 DE / Scrublet 都要用

## 2. QC：先看分布再定阈值

常用指标：

- `n_genes_by_counts`：检测到的基因数（太低 → 空液滴）  
- `total_counts`：UMI 总数  
- `pct_counts_mt`：线粒体比例（太高 → 破膜/死细胞）

**脑 vs 脾**：代谢与细胞大小不同，**不要照抄同一套阈值**。先画 violin / scatter，再过滤。

## 3. Doublet（Scrublet）

两个细胞进同一个液滴 → 表达像「混合类型」。Scrublet 模拟双细胞并打分。

- 高分不一定全删：致密簇可能虚高  
- 删完再聚类，注释时留意「不可能的混合 marker」

## 4. 归一化与 HVG

- `normalize_total` + `log1p`：比深度，再取对数  
- **HVG**：挑变异大的基因做下游图（省算力、降噪声）  
- `.raw`：常存全基因 log 表达，方便画 marker；`layers['counts']` 永远留原始计数

## 5. PCA / 邻域图 / UMAP / Leiden

- PCA：线性降噪，保留主要变异轴  
- Neighbors：在 PCA 空间建 kNN 图  
- UMAP：把图嵌到 2D（**好看 ≠ 欧氏距离真实**）  
- Leiden：在图上切簇；`resolution` 越大簇越多

## 6. Marker ≠ 注释完成

`rank_genes_groups`（Wilcoxon）是**探索性**排序。真正注释要：

1. 看 top genes 是否匹配已知 marker  
2. 用 violin / dotplot 确认模式  
3. 写进 `obs['cell_type']`（可迭代）

见 [`docs/markers_mouse.md`](docs/markers_mouse.md)。

## 7. 簇间 DE vs exploratory ranking

- Ranking：每个簇 vs rest，找「谁独特」  
- 更严谨的 DE：选定两组（如 B vs T），注意多重检验与生物学重复（单样本只有探索意义）

## 8. PAGA

把簇抽象成连通图，看**连续谱 / 分支**是否合理。脑发育、免疫激活常有连续结构；离散类型之间边应弱。

## 9. 脑 vs 脾：同一流水线，不同生物学

| 点 | 脑 (E18) | 脾 |
|----|----------|-----|
| 主要类型 | 神经元、祖细胞、胶质相关 | B/T/髓系、红细胞等 |
| QC | mt% 与基因数分布可能不同 | 常有红细胞高血红蛋白基因 |
| 轨迹 | 发育连续谱更值得看 PAGA | 类型更离散，PAGA 边更稀疏 |

## 10. 常见坑

1. 对已经 log 的矩阵再 `normalize_total`  
2. 用归一化矩阵做 Scrublet / 某些 HVG 方法（应回 counts）  
3. 把 UMAP 距离当定量证据  
4. 分辨率调到「想要的细胞类型数」而忽略稳定性  
5. 把两个无关组织硬整合却不评估生物学合理性  

## 11. 本次集群实跑结果（备忘）

作业链：`scrna_dl → (scrna_brain ∥ scrna_spleen) → scrna_cmp`，分区 `cpu`。

| 数据集 | QC+doublet 后细胞 | Leiden 簇数 | 自动注释（示意） |
|--------|-------------------|-------------|------------------|
| 脑 neuron_1k_v3 | 889 | 7 | excitatory / progenitor / inhibitory 为主 |
| 脾 TM Droplet P4_7 | 3435 | 12 | B 为主，其次 T / myeloid |

要点：

- HVG 优先 `seurat_v3`，缺 `skmisc` 时自动回退 `seurat`（已在日志中提示）  
- 自动注释是 **marker score 多数表决**，必须对照 `figures/*_marker_dotplot.png` 与 CSV 再人工复核  
- 对比图：`figures/compare_umap_celltype.png`、`compare_qc_hist.png`、`compare_resolution.png`

## 带走的总原则

> **Counts 保真、QC 看图、参数写清、注释可复核、整合要克制。**
