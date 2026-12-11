# 项目经历

**scrna-seq｜单细胞转录组分析**  
个人项目｜2026.12  
GitHub：https://github.com/willping-z/scrna-seq  
技术栈：Python、Scanpy、AnnData、Scrublet、Leiden、PAGA、SLURM

- 搭建单细胞 RNA-seq 分析流程，当前完成小鼠脑（10x neuron_1k_v3）与脾脏（Tabula Muris Droplet），覆盖数据获取、质控、双细胞检测、降维聚类、细胞类型注释、差异表达与 PAGA。人类数据正在更新。
- 在 SLURM 集群以作业依赖链交付（下载 → 脑/脾并行分析 → 结果对照），沉淀可复现脚本与图文分析报告，原始大文件不入库。
- 质控后保留脑 889 个细胞、脾 3,435 个细胞；主结果分别为 7 个与 12 个 Leiden 簇，注释方向与神经谱系、免疫组成一致（兴奋性/祖细胞/抑制性；B/T/髓系等）。
- 对照两套组织的 QC 分布与分辨率敏感性，明确阈值需按组织调整，未将无关组织强行整合。

---

## 精简版

**scrna-seq｜单细胞转录组分析**｜个人项目｜2026.12  
完成小鼠脑、脾两套数据的单细胞分析（QC、Scrublet、聚类注释、DE、PAGA），并以 SLURM 作业链复现。质控后脑 889、脾 3,435 个细胞，输出图件、表格与分析报告。人类数据正在更新。  
仓库：https://github.com/willping-z/scrna-seq

---

## English

**scrna-seq | single-cell RNA-seq analysis**  
Personal project | Dec 2026 | Python, Scanpy, AnnData, Scrublet, Leiden, PAGA, SLURM  
https://github.com/willping-z/scrna-seq

- Built an scRNA-seq analysis pipeline. Current release covers 10x mouse brain and Tabula Muris spleen droplet data, including QC, doublet detection, clustering, cell-type annotation, differential expression, and PAGA. Human data is being added.
- Ran the workflow on a SLURM cluster as a dependent job chain and packaged reproducible scripts plus a written analysis report.
- Retained 889 brain cells and 3,435 spleen cells after QC, with 7 and 12 Leiden clusters in the primary results.
- Compared tissue-specific QC and clustering resolution without forcing cross-tissue integration.
