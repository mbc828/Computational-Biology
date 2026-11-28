# SHXD–PJI: baicalein, patient transcriptomics, and molecular simulations

本目录对应公开仓库 `mbc828/Computational-Biology`。当前文稿基线为 **JEO final manuscript v09**；英文题目为 *Baicalein attenuates inflammation in macrophages stimulated with heat-killed Staphylococcus aureus: evidence from patient transcriptomics, molecular simulations, and cell-based assays*。

## 当前公开内容

| 路径 | 内容 |
|---|---|
| `manuscript/SHXD_PJI_JEO_v09_final_text.md` | 最终英文主稿的可检索文本、2 个表格、图注及正文图链接 |
| `manuscript/SHXD_PJI_JEO_v09_supplementary_text.md` | 英文补充材料文本、9 个补充表及 17 幅补充图链接 |
| `02_figures/main/` | 最终 7 幅正文图的 PNG 文件 |
| `02_figures/high_resolution_tiff/` | 与最终正文图像素一致的 600 DPI TIFF 文件 |
| `02_figures/supplementary/` | 17 幅补充图 |
| `02_figures/graphical_abstract/` | 最终图文摘要的 TIFF 与 PNG 文件 |
| `02_figures/figure_manifest.csv` | 24 幅正文／补充图的尺寸、图注、来源媒体关系和 SHA-256 |
| `03_code/public/` | 经路径占位处理的分析、统计、制图与质量控制代码快照 |
| `04_data/processed/` | 转录组、网络、结构、能量、突变体、抗菌和其他处理后数据 |
| `04_data/processed/SHXD_PJI_JEO_Supplementary_Data_v01.xlsx` | 最终可机读补充数据，共 22 个工作表 |
| `04_data/md_parameters/` | MD 参数、拓扑及逐体系参数映射 |
| `REPRODUCIBILITY.md` | 数据、代码与复现说明 |
| `MANIFEST_SHA256.json` | 当前公开文件的 SHA-256 清单 |

`manuscript/` 中的 v90–v95 文本仅作为历史版本保留；当前版本以 v09 文件为准。本地 DOCX 投稿包、签署文件和声明表不上传。

## 数据来源与复现

公共原始数据由论文所列 GEO、PDB、ProteomeXchange 编号和参考文献标识。公开代码是来源快照，并非无需配置的一键管线；运行前请阅读 `03_code/public/README.md`，配置输入路径、软件环境和依赖。

完整 MD 轨迹因体积较大，按论文的数据可得性声明通过通讯作者提供。原始 WB 全膜、ELISA 原始板级记录、抗菌原始照片及投稿 Source Data 附件不在本公开仓库中；患者可识别信息、本地临时目录和内部审计工作目录同样排除。

## 本次最终图件修正

图 6 使用最终核定的红通道死菌计数、每组 3 个生物学重复／视野的稿件口径及 `1 × 10⁶ CFU/mL` 检测下限。相关处理后计数和公开脚本已同步。图 7 已替换为最终机制图；最终 1–6 号正文 PNG 与对应 600 DPI TIFF 经逐像素核对一致。
