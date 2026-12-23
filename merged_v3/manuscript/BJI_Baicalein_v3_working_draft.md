# Pathogen signals in bone and joint infection and the response to baicalein: clinical k-mer reanalysis and an IKK-sensitive macrophage phenotype

Research article  •  Illustrated working draft  |  Antibacterial results pending

Baichuan Mu1,2,#, Yinzhong Chen2,#,*, Wei Guo2,#, Wenlong Yan2, Sheng Wang2, Xicheng Duan2, Ruiqi Wang2, Qingwei Jia1

1 School of Sports Medicine and Rehabilitation, Shandong First Medical University & Shandong Academy of Medical Sciences, Tai'an 271000, Shandong, China.

2 Second Affiliated Hospital of Shandong First Medical University, Tai'an 271000, Shandong, China.

Baichuan Mu, Yinzhong Chen and Wei Guo contributed equally to this work and share first authorship.

* Correspondence: Yinzhong Chen (cyz89092025@163.com).


## Abstract

Background. In infection models, an apparent anti-inflammatory effect can follow a fall in bacterial burden. We asked whether baicalein modulates macrophage responses when bacterial replication cannot account for the result, and examined the clinical context for a separate antibacterial evaluation.

Methods. We reanalyzed 51 archived targeted-capture sequencing files from 25 bone and joint infection cases. In an independent prosthesis sonication-fluid RNA-seq cohort, we compared 53 periprosthetic joint infections with 40 aseptic failures. We examined baicalein responses to heat-killed Staphylococcus aureus (HKSA) in five matched THP-1 macrophage batches with and without prior IκB kinase (IKK) inhibition, and measured phosphorylation in three overlapping batches. Molecular simulations provided structural hypotheses.

Results. Sixteen cases yielded 122 bacterial gene calls. Among eight report-comparable cases, 23 findings extended beyond the original reports. The public cohort showed higher IL1B, IL6 and TNF expression and a higher NF-κB transcriptional score in infection. Baicalein reduced the HKSA-induced increments in IL-1β, IL-6 and TNF-α by 41.2%, 43.5% and 50.6%, respectively. Prior IKK inhibition attenuated each effect in every batch. Both phospho-to-total protein ratios declined with baicalein.


> **PLACEHOLDER — AUTHOR ACTION REQUIRED:** [AB1] Direct antibacterial outcome and uncertainty: ____________________.

Conclusions. Baicalein attenuated inflammatory readouts in a nonreplicating bacterial stimulus model. The pharmacological pattern implicates an IKK-sensitive response but does not establish direct IKKβ engagement or benefit in infected joints.

Keywords: bone and joint infection; targeted metagenomics; baicalein; macrophages; NF-κB; cytokines


## 1. Introduction

In bone and joint infection (BJI), identifying a microorganism and explaining inflammation at the implant interface are distinct clinical problems. A sequencing report may name a likely organism without describing all resistance or adhesion determinants represented in the reads. Conversely, a host transcriptome can describe inflammation without identifying which organism or cell population produced it [1,2,6]. Each data source answers a different question.

This distinction also matters in drug studies. When live bacteria stimulate immune cells, a compound that reduces bacterial abundance may lower cytokine release even if it has no effect on the cellular response to a given stimulus. A nonreplicating stimulus removes this particular explanation. It does not rule out changes in cell number, metabolism or recognition of the stimulus.

Baicalein is a chemically defined flavone reported in Sanhuang Xiexin Decoction (SHXD) [5]. Its ability to modulate NF-κB-associated responses in macrophages is already documented [7]. The question here was narrower: how much of the response to baicalein remains after pharmacological inhibition of IKK in macrophages challenged with staphylococcal material? A measurable change in this incremental response would inform pathway interpretation without requiring a claim of direct binding.

We first assessed what archived clinical reads and an independent host cohort could establish about the disease context. We then evaluated purified baicalein, selected independently of the clinical k-mer calls. The macrophage comparison and the direct antibacterial assessment address distinct outcomes. Neither serves as a diagnostic validation of the other.


## 2. Materials and methods


### 2.1 Clinical data and units of analysis

The retrospective series comprised 25 BJI cases tested between April 2025 and September 2026. The archive contained 41 de-identified reports and 51 host-depleted, low-complexity-filtered MetaCAP files (6,916,041 single-end reads). Nine samples had repeat runs. We counted each case once for case-level summaries and kept sample events separate. Thirteen prioritized events from 11 patients informed a descriptive clinical review; this subset was not used to estimate diagnostic accuracy.

ReMine-BJI screened bacterial targets derived from CARD and VFDB [3,4]. The reporting panel contained 2,681 genes after shared-sequence filtering. High-confidence and suggestive findings were tabulated separately. We compared eligible resistance calls with RGI/CARD and reviewed report concordance only where corresponding records were sufficiently detailed. Agreement with a second computational method was not interpreted as phenotypic susceptibility. Archived software, versioned panel specifications and sensitivity analyses belong with the computational supplement.


### 2.2 Independent host transcriptomes

GSE255786 comprised 53 sonication-fluid profiles from periprosthetic joint infection (PJI) and 40 from aseptic failure [6]. These were not patients from the local sequencing series. Duplicate gene identifiers were collapsed, low-expression features filtered and 13,619 features retained for trimmed mean of M-values normalization and edgeR quasi-likelihood analysis [8,9]. We report log₂ fold changes for infection versus aseptic failure and Benjamini–Hochberg false discovery rates (FDRs). The culture-defined S. aureus subset shared the same controls.

We used signed weights for the top 100 human PROGENy NF-κB targets to summarize downstream transcription [10]. A sensitivity analysis excluded the three cytokine genes, IKBKB and myeloid proxy genes from scoring and included a myeloid expression proxy as a covariate. This analysis addresses part of the variation in cell composition; it is not a kinase assay.


### 2.3 Compound selection and structural evidence

A prior comparison of 16 SHXD constituents combined published evidence, chemical identification, exposure information, network properties, rule-based safety estimates and a descriptor-based compatibility measure. The score did not use the BJI cases or measured antibacterial potency. Purified commercial baicalein, not a whole decoction, was the intervention. Published chemical profiles were used for identity and provenance, not to estimate joint exposure [5].

We reviewed triplicate molecular dynamics (MD) summaries for baicalein with SrtA, FtsZ, GyrB and CrtM and compared IKKβ wild-type and modeled alanine substitutions. Bacterial MM/GBSA summaries used 40 frames from 60–100 ns; the IKKβ analysis used 51 frames from 80–100 ns. We treated trajectories, not frames, as replicate simulations. Endpoint energies excluded entropy and were not pooled across proteins [11,12]. For IKKβ, local contacts counted heavy-atom pairs separated by less than 4.5 Å. Changes in contact counts were compared with changes in related flavones. We examined time-window sensitivity before interpreting ligand rankings.


### 2.4 Direct antibacterial assessment


> **PLACEHOLDER — AUTHOR ACTION REQUIRED:** [AB2] Verified strain provenance, assay provenance, comparator, endpoint definition and independent experimental units: ____________________.


### 2.5 Macrophage measurements

PMA-differentiated THP-1 macrophages [13] were challenged with heat-killed S. aureus (HKSA; commercial strain BNCC330041). The material did not originate from the clinical cohort. Nine conditions were represented within each of five author-mapped culture batches (P10–P14): vehicle, IKK-16 alone, HKSA alone, HKSA with IKK-16, HKSA with baicalein at 6, 12, 24 or 48 µM, and HKSA with both 24 µM baicalein and IKK-16. The main contrast used 24 µM baicalein; IKK-16 was a pharmacological probe, not a selective test of direct baicalein binding [14].

Supernatants at 24 h were assayed for IL-1β, IL-6 and TNF-α (MultiSciences EK101B, EK106 and EK182). One observation per batch and condition was recorded on each analyte-specific plate. Plate-specific quadratic calibration used duplicate standards. The ELISA2135 archive reports all concentrations in pg/mL; the IL-1β source label was corrected against the standard series without rescaling values. The 135 records represent five matched batches, not 135 biological replicates.

Immunoblots from P12–P14 quantified phospho-IκBα/total IκBα and phospho-p65/total p65 by ImageJ densitometry [15]. These three batches overlap with the cytokine series. The assays therefore measure complementary endpoints rather than independent replication cohorts. Nuclear and cytoplasmic p65 fractions were exploratory signal proportions, not measures of absolute translocation.


> **PLACEHOLDER — AUTHOR ACTION REQUIRED:** [V1] Metabolic activity: verified CCK-8 source, batch structure, reference and blank corrections, and matched comparisons: ____________________.


### 2.6 Statistical analysis

For each cytokine we defined H as HKSA alone, B as HKSA with baicalein, I as HKSA with IKK-16 and BI as HKSA with both compounds. The baicalein effect was B−H without and BI−I with prior IKK inhibition. Their within-batch difference, (BI−I)−(B−H), is positive when prior inhibition attenuates a negative baicalein effect. We used two-sided paired t tests (4 degrees of freedom) and Bonferroni adjustment across the three cytokine interactions. Pointwise 95% confidence intervals (CIs) are not multiplicity-adjusted.

For individual contrasts we adjusted five tests per cytokine: H versus vehicle, B versus H, I versus H, BI versus I, and unstimulated IKK-16 versus vehicle. Percent reduction was 100 × (mean H − mean B)/(mean H − mean vehicle), not a percentage of total H. We show the five batch-level contrasts because distributional assumptions are difficult to assess at n = 5. Immunoblot ratios are reported as mean ± sample SD; the original blot panels show one-way ANOVA with Bonferroni-adjusted comparisons. Transcriptomic, simulation and culture data were not treated as paired observations across studies.


## 3. Results


### 3.1 Gene-level findings extended beyond some clinical reports

ReMine-BJI identified bacterial signals in 16 of 25 cases (64%). Of 122 calls, 88 were high-confidence and 34 suggestive (Figure 1). RGI reproduced 33 of 39 comparable resistance calls (84.6%). Reassignment of reads at clustered sites corrected an apparent homozygous rpoB L466S call. These results describe reuse of archived reads rather than a prospective comparison of diagnostic tests.



![Figure 1](../figures/Figure_01.png)



Figure 1. Overview of bacterial panel screening. A: detected-signal distributions and decision thresholds (dashed lines indicate group mean k-mer breadth); B: comparison with MetaCAP reports; C: top 15 frequently detected genes/families; D: numbers of cases with high-confidence calls for key clinical genes: mecA in three cases (excluding MC0176, which had clinical-record positivity only) and icaA in two cases (MC0176 and MC181).

Of eight cases with sufficiently detailed reports, six showed full organism-level agreement, one partial agreement and one discordance. The 23 additional gene-level findings were candidates for review, not new infections. Three cases met the computational criterion for mecA. A fourth had a clinical notation only. Only one of these four cases had documented clinical confirmation of methicillin-resistant S. aureus. High-breadth icaA signals in two cases did not establish biofilm formation (Figure 2). In the selected clinical review, MetaCAP reports identified organisms in 11/13 events and cultures in 7/13; incomplete testing precluded an accuracy estimate.



![Figure 2](../figures/Figure_02.png)



Figure 2. Integrated resistance-determinant and virulence profiles (high-confidence calls). A,B: only the 13 cases with high-confidence resistance calls are displayed; the 16 total positive cases additionally include those with only suggestive or virulence calls. A: heatmap of resistance determinants, with colors indicating maximum k-mer breadth across repeat runs. B: antimicrobial-class composition per sample; individual genes may map to multiple classes. C: heatmap of 30 virulence genes in the eight cases with high-confidence virulence calls; colors and values indicate maximum k-mer breadth. Efflux-pump abbreviations: MFS, major facilitator superfamily; RND, resistance-nodulation-cell division; ABC, ATP-binding cassette; SMR, small multidrug resistance; MATE, multidrug and toxic compound extrusion.


### 3.2 Infection was associated with a downstream inflammatory signature

The three cytokine transcripts were more abundant in PJI than in aseptic failure, whereas IKBKB was not (Figure 3; Table 1). The NF-κB footprint, based on 89 measured targets, differed by 1.33 cohort SD (95% CI 1.05–1.62). The difference persisted after removing overlapping genes and adjusting for the myeloid proxy (0.79 SD, 95% CI 0.50–1.07). The eight culture-defined S. aureus cases showed the same direction for all three cytokines. This subset was not an independent replication cohort.



![Figure 3](../figures/Figure_03.png)



Figure 3. Transcriptomic differences between PJI and aseptic failure (AF) in prosthesis sonication fluid. (A) Principal component analysis of 53 PJI and 40 AF samples. (B) Volcano plot of all 13,619 genes tested. Dashed lines mark BH FDR < 0.05 and |log₂FC| > 1; 1,223 genes were upregulated and 261 were downregulated in PJI relative to AF. (C, D) Gene Ontology biological processes enriched among upregulated and downregulated genes, respectively. The query sets contained 1,036 and 242 annotated genes, respectively, against a background of 11,997 genes; 5,086 terms were tested per direction. Point size indicates the number of overlapping genes and color denotes −log₁₀(BH FDR). (E, F) Neutrophil and myeloid marker scores, respectively. Each point represents one patient sample; bars show the mean ± SD.

Table 1. Host RNA abundance in GSE255786 relative to aseptic failure (40 controls).



| Gene | PJI, n = 53: log₂FC | FDR | S. aureus PJI, n = 8: log₂FC |

| --- | --- | --- | --- |

| IL1B | 5.34 | 2.51 × 10⁻¹⁸ | 5.96 |

| IL6 | 3.70 | 1.01 × 10⁻¹² | 4.28 |

| TNF | 1.44 | 2.83 × 10⁻⁶ | 1.69 |

| IKBKB | −0.07 | 0.710 | 0.01 |




### 3.3 Compound selection and the limits of structural ranking

Baicalein ranked first in the composite prioritization, but not by network centrality alone (0.476 versus 0.488 for berberine; Figure 4). Neither the score nor the clinical calls identified an active ingredient of the decoction. The chemical screen provided a rationale for studying the purified flavone.



![Figure 4](../figures/Figure_04.png)



Figure 4. Candidate selection, docking scores, and IKKβ endpoint energy estimates. (A) Chemical records for Sanhuang Xiexin Decoction (SHXD) and evidence from periprosthetic joint infection (PJI) informed the selection of compounds for structural analysis. Commercial baicalein was tested in the macrophage assays. (B) AutoDock Vina scores for six compounds against five targets. (C) Entropy-free MM/GBSA estimates for five primary ligands and the supplementary comparator emodin in the modeled IKKβ pocket. Each point represents one trajectory (80–100 ns); diamonds and error bars show the mean and SD across three trajectories per ligand.

The bacterial simulations generated hypotheses about four proteins (Table 2). In the IKKβ models (Figure 5), I165A changed the mean contact count by −11.46 pairs for baicalein and +11.16 for apigenin. In contrast, the wild-type endpoint difference between baicalein and oroxylin A changed sign across successive trajectory windows (−0.54, −0.85 and +3.36 kcal/mol). We therefore did not infer an affinity ranking or use the models to assign the cellular response to a binding site.



![Figure 5](../figures/Figure_05.png)



Figure 5. Representative baicalein and IKK-16 poses and the effects of modeled IKKβ substitutions. (A–C) Baicalein in the ATP pocket, shown in the full structure and in close-up. The pose is the medoid of the first baicalein trajectory (88.4 ns); Glu61 and Ile165 are highlighted in the pocket view. (D) Medoid of the IKK-16 reference trajectory (92.0 ns). (E) Superposition of the baicalein (magenta) and IKK-16 (cyan) poses. (F) Mean differences in entropy-free MM/GBSA estimates (ΔΔG = mutant minus wild type, kcal/mol) for I165A and D166A; n = 3 trajectories per system.

Table 2. Archived bacterial MM/GBSA estimates for baicalein. Values are descriptive means ± SD of three simulation summaries, not experimentally measured affinities.



| Model | Estimate (kcal/mol) | Interpretive limit |

| --- | --- | --- |

| SrtA | −21.39 ± 3.67 | No adhesion phenotype inferred |

| FtsZ | −18.42 ± 5.94 | No functional inhibition inferred |

| GyrB | −17.63 ± 9.88 | Large between-trajectory variation |

| CrtM | −26.41 ± 0.41 | Redocking RMSD 2.972 Å; summary only, original trajectories not verified here |




### 3.4 Direct antibacterial phenotype


> **PLACEHOLDER — AUTHOR ACTION REQUIRED:** [AB3] Independent observations, effect estimates and uncertainty, endpoint boundaries and figure: ____________________.


### 3.5 Baicalein lowered phosphorylation ratios and cytokine release under HKSA stimulation

In three matched batches, the mean phospho-IκBα/total IκBα ratio rose from 0.265 ± 0.026 with vehicle to 0.965 ± 0.022 with HKSA and was 0.513 ± 0.042 with HKSA plus baicalein. The corresponding phospho-p65/total p65 ratios were 0.124 ± 0.004, 0.775 ± 0.003 and 0.381 ± 0.012. The cytokine response showed a consistent direction across the three analytes (Figure 6; Table 3).



![Figure 6](../figures/Figure_06.png)



Figure 6. NF-κB signaling and supernatant cytokines in HKSA-stimulated THP-1 macrophages. (A) Whole-cell blots for phosphorylated and total IκBα and p65, with β-actin as the loading control. (B, C) Phosphorylated-to-total IκBα and p65 ratios, respectively. (D) Nuclear and cytoplasmic p65 blots. (E, F) Exploratory fractions of the measured p65 signal, N/(N+C) and C/(N+C), calculated from nuclear (N) and cytoplasmic (C) signals on the same membrane without cross-normalization to fraction-specific controls. The order in A–F is control, HKSA plus 24 µM baicalein, and HKSA alone. Bars show mean ± SD across three independent culture batches (P12–P14); brackets indicate Bonferroni-adjusted comparisons following one-way ANOVA (**P < 0.01, ***P < 0.001, ****P < 0.0001). (G–I) Supernatant IL-1β, IL-6, and TNF-α, respectively. Symbols identify culture batches P10–P14; each point represents one supernatant assayed in one well per cytokine. Horizontal summaries show mean ± SD across the five batches per condition. Comparisons were matched within batch (Section 2.6). All three cytokine concentrations are reported in pg/mL. BAI, baicalein; doses are in µM.

Table 3. Cytokine concentrations in pg/mL, mean ± SD across five matched batches. BAI, baicalein; I, IKK-16. BAI concentrations in µM.



| Condition | IL-1β | IL-6 | TNF-α |

| --- | --- | --- | --- |

| Vehicle | 7.19 ± 0.37 | 14.38 ± 0.50 | 140.65 ± 3.85 |

| I alone | 7.25 ± 0.35 | 14.44 ± 0.52 | 141.37 ± 3.73 |

| HKSA | 12.08 ± 0.51 | 20.85 ± 0.82 | 225.26 ± 4.35 |

| HKSA + BAI 6 | 11.29 ± 0.41 | 20.07 ± 0.44 | 209.23 ± 3.45 |

| HKSA + BAI 12 | 10.39 ± 0.38 | 18.93 ± 0.42 | 197.13 ± 3.59 |

| HKSA + BAI 24 | 10.07 ± 0.40 | 18.03 ± 0.38 | 182.48 ± 3.04 |

| HKSA + BAI 48 | 9.06 ± 0.34 | 17.38 ± 0.35 | 172.06 ± 2.70 |

| HKSA + I | 8.67 ± 0.31 | 16.54 ± 0.37 | 164.78 ± 3.46 |

| HKSA + BAI 24 + I | 8.66 ± 0.28 | 16.54 ± 0.34 | 164.64 ± 3.29 |




> **PLACEHOLDER — AUTHOR ACTION REQUIRED:** [V2] Matched metabolic activity and uncertainty: ____________________.


### 3.6 Prior IKK inhibition attenuated the incremental baicalein response

At 24 µM, baicalein reduced the mean HKSA-induced increment by 41.2% for IL-1β, 43.5% for IL-6 and 50.6% for TNF-α. With prior IKK-16, the additional mean reductions were only 0.009, 0.006 and 0.14 pg/mL, respectively. The interaction contrast was positive in every batch for each cytokine (Figure 7; Table 4). These are three correlated readouts from five batches, not 15 independent confirmations.

Table 4. Paired effects in pg/mL (pointwise 95% CI). P₅ adjusts five contrasts per cytokine; P₃ adjusts the three interaction tests. Positive interactions indicate attenuation.



| Analyte | BAI effect, no IKK-16 | P₅ | Interaction contrast | P₃ |

| --- | --- | --- | --- | --- |

| IL-1β | -2.014 (-3.057, -0.972) | 0.0292 | 2.005 (0.974, 3.036) | 0.0171 |

| IL-6 | -2.814 (-4.037, -1.591) | 0.0154 | 2.808 (1.579, 4.038) | 0.00951 |

| TNF-α | -42.770 (-48.259, -37.282) | 0.000135 | 42.627 (37.236, 48.019) | 7.65e-05 |





![Figure 7](../figures/Figure_07.png)



Figure 7. Each line connects the effect of adding 24 µM baicalein to HKSA-stimulated cells in the same culture batch without and with prior IKK inhibition. Each panel uses its own vertical scale. Zero indicates no incremental effect, not absence of cytokine release.

A smaller absolute reduction could follow simply from a smaller residual response. A post hoc proportional model predicted additional reductions of 0.566, 0.911 and 11.75 pg/mL, respectively. These exceeded the observed reductions in all five batches per cytokine, but the two-sided exact sign test yielded P = 0.0625 for each. The analysis cannot exclude a response floor.


## 4. Discussion


### 4.1 What the clinical evidence contributes

The clinical records illustrate why a gene call, a resistance phenotype and an inflammatory response must be kept separate. The gap between four mecA-related records and one documented clinical confirmation is particularly instructive. Some records lacked the information needed to adjudicate disagreement. A positive signal does not by itself establish resistance in the organism responsible for a particular infection. The clinical analysis supports the choice of disease context, not the selection of baicalein or an inference that the compound targets mecA or icaA.

The public RNA-seq cohort adds a complementary observation: inflammatory transcripts and a downstream NF-κB score differed between infection and aseptic failure, even though IKBKB transcript abundance did not. A change in transcriptional output need not be accompanied by a change in kinase transcript abundance. Mixed cell populations and recruitment of myeloid cells remain alternative explanations. Without patient-level linkage we cannot associate local microbial signals with individual host scores.


### 4.2 Separating cytokine suppression from reduced bacterial replication

The most informative feature of the macrophage experiment is the nature of the stimulus. Because the staphylococcal material was nonreplicating, slower bacterial growth cannot explain the decline in cytokine release in that assay. This isolates one interpretation of the response without proving that the effect is entirely intracellular. Altered stimulus recognition, direct interactions with bacterial material, altered secretion and changes in viable cell number remain possible. Metabolic activity, even when measured, is not a direct cell count.


> **PLACEHOLDER — AUTHOR ACTION REQUIRED:** [AB4] Compare the verified antibacterial and macrophage findings, including discordant or null effects and limits on comparing exposure across assays: ____________________.


### 4.3 An IKK-sensitive phenotype is not evidence of target occupancy

Previous work linked baicalein to NF-κB responses in LPS-stimulated macrophages [7]. Here the primary pharmacological question was whether the effect of adding baicalein differed after IKK inhibition. The within-batch interaction tests address this question directly. Comparing a significant effect in one condition with a nonsignificant effect in another would not. The associated phosphorylation changes support pathway involvement, but neither pharmacological occlusion nor a modeled contact identifies the molecular target.

The post hoc residual-response comparison suggests that a simple proportional model does not describe the observed means well. Five batches provide limited resolution for a distribution-free test, however. Saturation, off-target inhibitor effects and convergence on downstream signaling can all generate apparent nonadditivity. Window-sensitive structural estimates further argue against identifying a specific binding mechanism from the present data.


### 4.4 Scope and limitations

The local series was small, capture-dependent and incompletely documented for clinical comparison. The eight comparable cases and 13 review events represent different denominators. Drug responses were not measured in the patients. The cell line does not reproduce a joint containing an implant, recruited immune cells and viable microorganisms. Reduced inflammation need not improve pathogen clearance and could impair host defense. No patient exposure, net therapeutic benefit or efficacy of the whole decoction can be inferred.


## 5. Conclusions

Archived sequencing identified candidate microbial determinants beyond some routine reports. In a separate macrophage model, baicalein reduced cytokine release in response to nonreplicating staphylococcal material, and prior IKK inhibition attenuated this effect. These results distinguish the observed response from an explanation based solely on reduced bacterial replication. They do not establish direct IKKβ binding or clinical efficacy.


> **PLACEHOLDER — AUTHOR ACTION REQUIRED:** [AB5] Final integrated conclusion after outcome review: ____________________.


## Declarations

Ethics. The Ethics Committee for Biomedical Research Involving Human Subjects of the Second Affiliated Hospital of Shandong First Medical University approved retrospective use of de-identified clinical data and waived informed consent (2025-136). The public transcriptomic analysis used previously released data. No new patient intervention was undertaken.

Supplementary information. Supplement 1 presents complementary figures and tables. Supplements 2–5 cover the clinical audit, host assays and expression data, structural models and sensitivity analyses, respectively. Figure and table identifiers are local to each supplement.

Data availability. Public host data: GEO GSE255786. ReMine-BJI code and synthetic demonstration data: https://github.com/mbc828/shxd. Patient sequencing files are not included in the public demonstration package. The ELISA2135 data and batch-level calculations are documented in the source workbook. The final repository release and institutional access conditions require author confirmation.

Author contributions. Baichuan Mu contributed to conceptualization, methodology, investigation, data curation, and original-draft writing. Wei Guo contributed to conceptualization, methodology, funding acquisition, data curation, and original-draft writing. Sheng Wang, Ruiqi Wang, Wenlong Yan, and Xicheng Duan contributed to investigation, data curation, and validation. Qingwei Jia and Yinzhong Chen contributed to supervision, project administration, funding acquisition, and review and editing. The authors take responsibility for the integrity of the work.

Funding. This work was supported by the Shandong Provincial Medical and Health Science and Technology Development Plan (202304071411, 202509041203).

Competing interests. The authors declare no financial or personal relationships that could constitute a conflict of interest in relation to this work.

Writing assistance. Generative AI assisted with drafting and data cross-checks. The authors must review the integrated text, analyses and citations before submission.


## References

[1] Zimmerli W, Trampuz A, Ochsner PE. Prosthetic-joint infections. N Engl J Med. 2004;351(16):1645-1654. doi:10.1056/NEJMra040181.

[2] Arciola CR, Campoccia D, Montanaro L. Implant infections: adhesion, biofilm formation and immune evasion. Nat Rev Microbiol. 2018;16(7):397-409. doi:10.1038/s41579-018-0019-y.

[3] Alcock BP, Huynh W, Chalil R, et al. CARD 2023: expanded curation, support for machine learning, and resistome prediction at the Comprehensive Antibiotic Resistance Database. Nucleic Acids Res. 2023;51(D1):D690-D699. doi:10.1093/nar/gkac920.

[4] Liu B, Zheng D, Zhou S, Chen L, Yang J. VFDB 2022: a general classification scheme for bacterial virulence factors. Nucleic Acids Res. 2022;50(D1):D912-D917. doi:10.1093/nar/gkab1107.

[5] Huang, Z., Zhao, Z., Shi, H., et al. (2025) 'Sanhuang Xiexin Decoction ameliorates lipid disorders in obese mice via inducing browning of white adipose tissue and activating brown adipose tissue', Chinese Medicine, 20, 60. doi:10.1186/s13020-025-01111-3.

[6] Masters, T.L., Bhagwate, A.V., Dehankar, M.K., et al. (2022) 'Human transcriptomic response to periprosthetic joint infection', Gene, 825, 146400. doi:10.1016/j.gene.2022.146400.

[7] Fan, G.W., Zhang, Y., Jiang, X., et al. (2013) 'Anti-inflammatory activity of baicalein in LPS-stimulated RAW264.7 macrophages via estrogen receptor and NF-κB-dependent pathways', Inflammation, 36, pp. 1584–1591. doi:10.1007/s10753-013-9703-2.

[8] Robinson, M.D. and Oshlack, A. (2010) 'A scaling normalization method for differential expression analysis of RNA-seq data', Genome Biology, 11(3), R25. doi:10.1186/gb-2010-11-3-r25.

[9] Robinson, M.D., McCarthy, D.J. and Smyth, G.K. (2010) 'edgeR: a Bioconductor package for differential expression analysis of digital gene expression data', Bioinformatics, 26(1), pp. 139–140. doi:10.1093/bioinformatics/btp616.

[10] Schubert, M., Klinger, B., Klünemann, M., et al. (2018) “Perturbation-response genes reveal signaling footprints in cancer gene expression”, Nature Communications, 9, 20. doi:10.1038/s41467-017-02391-6.

[11] Hollingsworth, S.A. and Dror, R.O. (2018) 'Molecular dynamics simulation for all', Neuron, 99(6), pp. 1129–1143. doi:10.1016/j.neuron.2018.08.011.

[12] Valdés-Tresanco, M.S., Valdés-Tresanco, M.E., Valiente, P.A., et al. (2021) 'gmx_MMPBSA: A new tool to perform end-state free energy calculations with GROMACS', Journal of Chemical Theory and Computation, 17(10), pp. 6281–6291. doi:10.1021/acs.jctc.1c00645.

[13] Chanput, W., Mes, J.J. and Wichers, H.J. (2014) 'THP-1 cell line: an in vitro cell model for immune modulation approach', International Immunopharmacology, 23(1), pp. 37–45.

[14] Waelchli, R., Bollbuck, B., Bruns, C., et al. (2006) 'Design and preparation of 2-benzamido-pyrimidines as inhibitors of IKK', Bioorganic & Medicinal Chemistry Letters, 16(1), pp. 108–112.

[15] Schneider, C.A., Rasband, W.S. and Eliceiri, K.W. (2012) 'NIH Image to ImageJ: 25 years of image analysis', Nature Methods, 9(7), pp. 671–675. doi:10.1038/nmeth.2089.
