# 小鼠 marker 速查（教学用）

基因名为小鼠符号（首字母大写，如 `Pax6`）。列表为**教学示意**，注释时请结合 rank genes 与文献复核。

## A. 胚胎脑（E18）

| 细胞类型（示意） | 代表性 marker |
|------------------|---------------|
| 神经祖 / 放射胶质 | Sox2, Pax6, Hes5, Vim |
| 中间祖 | Eomes (Tbr2), Neurog2 |
| 兴奋性神经元 | Neurod2, Neurod6, Slc17a7 (Vglut1), Tbr1 |
| 抑制性神经元 | Gad1, Gad2, Dlx1, Dlx2, Slc32a1 |
| 星形胶质相关 | Aqp4, Gfap, Aldh1l1 |
| 少突 / OPC | Olig1, Olig2, Pdgfra, Mbp |
| 小胶质 | Cx3cr1, P2ry12, C1qa |
| 内皮 | Cldn5, Pecam1, Flt1 |
| 细胞周期 / 增殖 | Mki67, Top2a, Pcna |

## B. 脾脏（免疫）

| 细胞类型（示意） | 代表性 marker |
|------------------|---------------|
| B 细胞 | Cd79a, Cd79b, Ms4a1, Cd19, Ighm |
| 浆细胞 | Jchain, Xbp1, Sdc1 |
| T 细胞（泛） | Cd3d, Cd3e, Cd3g, Cd2 |
| CD4 T | Cd4 |
| CD8 T | Cd8a, Cd8b1 |
| NK | Ncr1, Klrb1c, Gzma |
| 单核 / 巨噬 | Cd14, Csf1r, Adgre1, Lyz2 |
| 树突 | Flt3, Itgax, Cst3 |
| 中性粒 | S100a8, S100a9, Ly6g |
| 红细胞 / 红系 | Hba-a1, Hba-a2, Hbb-bs, Gypa |
| 内皮 | Pecam1, Cdh5 |
| 基质 / 成纤维 | Col1a1, Pdgfra |

## 用法建议

1. 先 `rank_genes_groups`，再对照本表  
2. 用 `sc.pl.dotplot` / `violin` 确认共表达  
3. 一个簇多种强 marker → 考虑 doublet 或分辨率过高  
4. 红细胞在脾脏数据里很常见，注意血红蛋白基因主导的簇
