# 复现与数据说明

当前公开基线为 **SHXD-PJI JEO final manuscript v09**。

## 可直接核对的内容

- `manuscript/SHXD_PJI_JEO_v09_final_text.md`：最终英文主稿文本、表格、图注与图件链接。
- `manuscript/SHXD_PJI_JEO_v09_supplementary_text.md`：英文补充材料文本、9 个表格及 17 幅补充图链接。
- `02_figures/figure_manifest.csv`：24 幅图与最终 DOCX 内部媒体、像素尺寸、图注和 SHA-256 的对应关系；正文图另列出 600 DPI TIFF 路径。
- `02_figures/high_resolution_tiff/`：最终 Figures 1–7 的 600 DPI TIFF；对应 PNG 已逐像素核对。
- `02_figures/graphical_abstract/`：最终图文摘要。
- `04_data/processed/SHXD_PJI_JEO_Supplementary_Data_v01.xlsx`：22 个工作表的可机读补充数据，包括网络靶点与逐边关系、差异表达、GO、模块基因、MD 参数、能量、轨迹清单、突变体、抗菌和对接参数。
- `04_data/processed/tables_data/`：转录组、外部队列、结构指标、能量与残基分析的处理后表格。
- `04_data/processed/docking/extended_docking_parameters_v95.csv`：IL-17A 与 CASP1 等靶点的对接参数及重对接 RMSD；文件名保留历史编号，不代表当前稿件版本。
- `04_data/processed/wetlab/`：抗菌统计工作簿与处理后汇总表。
- `04_data/processed/ml_core_gene_screen_20261002/`：机器学习结果摘要与图件。
- `04_data/processed/admet_xval/`：计算毒理交叉核对结果。
- `04_data/md_parameters/`：参数、拓扑文件和逐体系参数映射。
- `03_code/public/outputs/manuscript_v21_github_release/review_v98/update_figure6d_channel_qc.py`：最终图 6D 红通道计数与图件修正脚本。

## 运行前需要配置的内容

公开代码不是无配置的一键管线。需要配置本地路径、软件环境和原始输入。公共原始数据按论文中的 GEO、PDB、ProteomeXchange 编号获取；完整 MD 轨迹按数据可得性声明获取。主要依赖包括 Python、NumPy、pandas、Matplotlib、Pillow、R／Bioconductor、GROMACS、gmx_MMPBSA、AutoDock Vina 及相关结构分析工具。

## 公开边界

公开内容限于最终图件、处理后数据、代码快照、MD 参数与纯文本稿。原始 WB 全膜、ELISA 原始板级文件、抗菌原始照片、投稿 Source Data 附件、完整轨迹、患者可识别信息、签名与声明表、本地临时目录及内部审计文件不上传主仓库。

## 最终来源校验

- 主稿 DOCX SHA-256：`ef29ce6fd0ff8eabb22bf09f5b8cf248764b9ed4ca501ca87eb5b582bf767959`
- 补充材料 DOCX SHA-256：`394ea3328d5aa6d1ed4fff5579d567a570ba59977d2f105d371982e1ecf6f87e`
- 可机读补充数据 SHA-256：`9b31b78aebe6daf772c624b3ba60db7363ec34864ac6b612c260810dbcb63309`
- 最终 Figure 7 TIFF SHA-256：`0b87e43f6232e54245b6448d86f45d106dbd497bb0bf1676182a1223c91eb6b7`
- 最终图文摘要 TIFF SHA-256：`e9901477c5d575e01f350d25939011c4b64a93eaee8a28b3100720efb3759c3e`

根目录 `MANIFEST_SHA256.json` 用于逐项核对当前公开文件在传输后是否保持不变。
