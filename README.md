# scrna-seq

单细胞 RNA-seq 分析项目。当前已完成小鼠脑（10x）与脾脏（Tabula Muris Droplet）：QC → Scrublet → 归一化/HVG → PCA/UMAP → Leiden → marker → 注释 → 簇间 DE → PAGA。

人类单细胞数据正在更新。

## 数据集

| 代号 | 组织 | 来源 | 规模（约） |
|------|------|------|-----------|
| A | 小鼠 E18 脑 | [10x neuron_1k_v3](https://www.10xgenomics.com/datasets/1-k-brain-cells-from-an-e-18-mouse-3-standard-3-0-0) | ~1k 细胞 |
| B | 小鼠脾脏 | [Tabula Muris Droplet](https://tabula-muris.ds.czbiohub.org/) GEO `GSE109774` Spleen channels | 数千细胞 |

原始大文件不进 Git。用下载脚本拉取：

```bash
python scripts/download_data.py --dataset both
```

## 环境

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python -c "import scanpy, anndata; print(scanpy.__version__)"
```

或 conda：

```bash
conda env create -f environment.yml
conda activate scrna-mouse
```

## 集群提交（推荐，SLURM）

本机登录节点只负责装环境与 `sbatch`；下载与分析在 `cpu` 分区计算节点跑。

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# 一次提交：download → (brain ∥ spleen) → compare
bash scripts/slurm/submit_all.sh

# 看队列与日志
squeue -u $USER
tail -f logs/slurm/scrna_*.out
```

依赖链：`job_download` → 并行 `job_brain` / `job_spleen` → `job_compare`。

也可单独提交：

```bash
sbatch scripts/slurm/job_download.sh
sbatch --dependency=afterok:<DL_JOBID> scripts/slurm/job_brain.sh
sbatch --dependency=afterok:<DL_JOBID> scripts/slurm/job_spleen.sh
```

## 本地一键复现（小调试用）

```bash
python scripts/download_data.py --dataset both
python scripts/run_brain.py
python scripts/run_spleen.py
python scripts/run_compare.py
```

## 文档

- 流程说明：[`LEARNING.md`](LEARNING.md)
- Notebooks：`notebooks/00`–`03`（下载、脑、脾、对照）
- Marker 表：[`docs/markers_mouse.md`](docs/markers_mouse.md)

## 输出

- `figures/`：QC、UMAP、marker、PAGA 等图  
- `results/`：注释后的 `.h5ad`、marker/DE CSV  
- `data/processed/`：中间对象（本地生成，默认 gitignore）

## 流程示意

```text
Download → Load AnnData → QC → Scrublet → Normalize+HVG
  → PCA/Neighbors/UMAP → Leiden → Rank genes → Annotate
  → Cluster DE → PAGA → Export
```

两套数据均为单样本，未做跨组织批次整合。

## 报告与简历素材

- 图文报告：[`reports/小鼠scRNA分析报告_Demo_v1.docx`](reports/小鼠scRNA分析报告_Demo_v1.docx)
- 简历项目经历（可直接粘贴）：[`reports/简历项目经历_scrna-seq.md`](reports/简历项目经历_scrna-seq.md)

## 更新

人类单细胞数据正在更新。

## License / 数据归属

代码 MIT。原始数据版权归 10x Genomics 与 Tabula Muris 团队；请遵守各自数据使用条款并在发表时引用原文。
