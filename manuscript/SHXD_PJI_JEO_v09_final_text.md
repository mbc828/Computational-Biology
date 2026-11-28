<!-- JEO final manuscript v09; source DOCX SHA-256: ef29ce6fd0ff8eabb22bf09f5b8cf248764b9ed4ca501ca87eb5b582bf767959 -->

# Baicalein attenuates inflammation in macrophages stimulated with heat-killed Staphylococcus aureus: evidence from patient transcriptomics, molecular simulations, and cell-based assays

Baichuan Mu1,2,#, Yinzhong Chen2,#,*, Wei Guo2,#, Wenlong Yan2, Sheng Wang2, Xicheng Duan2, Ruiqi Wang2, Qingwei Jia1

1 School of Sports Medicine and Rehabilitation, Shandong First Medical University & Shandong Academy of Medical Sciences, Tai'an 271000, Shandong, China.

2 Second Affiliated Hospital of Shandong First Medical University, Tai'an 271000, Shandong, China.

Baichuan Mu, Yinzhong Chen and Wei Guo contributed equally to this work and share first authorship.

* Correspondence: Yinzhong Chen (cyz89092025@163.com).

Author emails: Baichuan Mu: mubaichuan828@163.com; Yinzhong Chen: cyz89092025@163.com; Wei Guo: 657981219@qq.com; Wenlong Yan: yanwenlong0525@163.com; Sheng Wang: 19166415984@163.com; Xicheng Duan: 1208523684@qq.com; Ruiqi Wang: 962089268@qq.com; Qingwei Jia: jiaqingwei2025@126.com.

## Abstract

Ethnopharmacological relevance: Sanhuang Xiexin Decoction (SHXD) comprises Scutellariae Radix, Coptidis Rhizoma, and Rhei Radix et Rhizoma. Its traditional uses include clearing heat, purging fire, and resolving toxicity. Baicalein, a flavonoid from Scutellaria baicalensis Georgi, is one of its constituents.

Aim of the study: To relate SHXD-associated targets to inflammation in periprosthetic joint infection (PJI) and test whether baicalein attenuates macrophage responses to heat-killed Staphylococcus aureus (HKSA).

Materials and methods: We analyzed prosthesis sonication-fluid transcriptomes from 53 PJI and 40 aseptic loosening samples (GSE255786) and mapped differentially expressed genes to SHXD network targets. We compared candidate compounds using docking, triplicate 100 ns molecular dynamics simulations, and MM/GBSA estimates. In HKSA-stimulated THP-1 macrophages, we measured phosphorylation by Western blotting and cytokine release by ELISA and examined the effect of IKK-16 pretreatment. Separate assays assessed antibacterial activity against methicillin-resistant S. aureus.

Results: Relative to aseptic loosening, 1,223 genes were upregulated and 261 downregulated in PJI; 28 of 51 network targets met the upregulation criteria. Five compounds maintained contacts in the IKKβ pocket during simulations. Baicalein (24 μM) lowered the p-IκBα/IκBα and p-p65/p65 ratios and reduced the HKSA-induced increases in IL-1β, IL-6, and TNF-α release by 53.8–66.0%. The reductions with baicalein were smaller after IKK-16 pretreatment. Baicalein also reduced bacterial survival in exploratory plate-count assays.

Conclusions: Baicalein attenuated NF-κB signaling and proinflammatory cytokine release in HKSA-stimulated macrophages. The simulations identify contacts in the IKKβ pocket that could be tested directly.

Keywords: baicalein; Scutellaria baicalensis; Sanhuang Xiexin Decoction; periprosthetic joint infection; Staphylococcus aureus; NF-κB; macrophage inflammation

Abbreviations: AF, aseptic loosening; BAI, baicalein; BH, Benjamini–Hochberg; CFU, colony-forming units; FDR, false discovery rate; HKSA, heat-killed Staphylococcus aureus; IKKβ, IκB kinase β; LOO, leave-one-out; MD, molecular dynamics; MM/GBSA, molecular mechanics/generalized Born surface area; MRSA, methicillin-resistant Staphylococcus aureus; NF-κB, nuclear factor κB; PJI, periprosthetic joint infection; SHXD, Sanhuang Xiexin Decoction; WB, Western blotting.

## 1. Introduction

In periprosthetic joint infection (PJI), bacteria can persist at the implant interface, where the host inflammatory response contributes to tissue injury and osteolysis (Tande and Patel, 2014). Identifying inflammatory signals at the infected interface could reveal host responses that can be modulated alongside efforts to clear the pathogen.

One such signal is activation of the IKKβ–NF-κB pathway. Bacterial stimuli activate pattern-recognition receptors, and IKKβ promotes IκB phosphorylation and p65 activation (Hayden and Ghosh, 2012). Phosphorylation of IκBα and p65 thus provides a way to relate a bacterial stimulus to cytokine release in macrophages. The NLRP3 inflammasome also contributes to inflammatory responses but represents a distinct signaling mechanism (Swanson et al., 2019).

Sanhuang Xiexin Decoction (SHXD) offers a starting point for identifying compounds that might modulate these responses. The formula combines Scutellariae Radix, Coptidis Rhizoma, and Rhei Radix et Rhizoma and is traditionally used to clear heat, purge fire, resolve toxicity, and arrest bleeding. Experimental studies have described immunomodulatory and anti-inflammatory effects of the formula (Li et al., 2010; Shih et al., 2007; Wu et al., 2022). Baicalein is one of the flavonoids characterized in the root of Scutellaria baicalensis Georgi (Lamiaceae), the source of Scutellariae Radix (Zhao et al., 2019).

We first examined whether genes linked to SHXD constituents were differentially expressed at the infected implant interface. We then compared how candidate compounds interacted with the IKKβ pocket in molecular simulations. To determine how baicalein affected host signaling, we measured NF-κB-related phosphorylation and cytokine release in THP-1 macrophages stimulated with heat-killed S. aureus (HKSA), including a comparison with the IKK inhibitor IKK-16. Separate exploratory assays examined antibacterial activity against methicillin-resistant S. aureus (MRSA).

## 2. Materials and methods

### 2.1 Study design and sources of evidence

Published analyses of SHXD provided the compound list for network and structural analyses. The macrophage experiments used baicalein as a chemically defined compound. Figure 1A and Table 1 summarize these analyses and their respective units of observation: patient samples for gene expression, trajectories for molecular simulations, independent cell experiments for cytokine release, and plates for colony counts. Further details are provided in the Supplementary Information.

### 2.2 Chemical records and network pharmacology

Published UPLC-HRMS data documented 58 constituents in SHXD and 98 rat plasma records, comprising 31 parent compounds and 67 metabolites (Huang et al., 2025). We selected six parent compounds for structural analysis: baicalein, wogonin, berberine, emodin, apigenin, and oroxylin A. We obtained their structures from PubChem, protonated them, and optimized their geometries. Appendix Table H4 lists the compound identifiers and the level of evidence for each record.

We compiled human targets of SHXD compounds from SwissTargetPrediction, TCMSP, HERB, GeneCards, and the literature. After standardizing target names to UniProt symbols, we identified those also implicated in PJI by GSE255786, PXD038928, PXD058084, or published studies. The resulting herb–compound–target–pathway network included 16 compounds. We ranked network nodes by normalized degree, weighted degree, betweenness, and PageRank. For the 51 network targets, we assessed transcript detection, significance after false discovery rate (FDR) correction, and upregulation under the strict criteria defined below. We used only two prespecified gene aliases: IL8 for CXCL8 and CD64B for FCGR1B.

### 2.3 Patient transcriptomic analysis

GSE255786 contains RNA-seq profiles from fluid collected by sonication of prostheses to sample the implant interface (Masters et al., 2022). We matched identifiers in the count data to GEO metadata and the original clinical diagnoses. Clinical records alone determined group assignment: 53 samples were classified as PJI and 40 as aseptic loosening.

We analyzed differential expression with edgeR 4.10.1 in R 4.6.1 (Robinson et al., 2010). After aggregating counts for duplicate GeneIds, we applied filterByExpr and retained 13,619 features for TMM normalization (Robinson and Oshlack, 2010). We used principal component analysis to visualize normalized log counts per million (logCPM) and retained all samples. In the quasi-likelihood models, strict differential expression required both a Benjamini–Hochberg (BH) FDR < 0.05 and an absolute log₂ fold change (|log₂FC|) > 1. Sensitivity analyses assessed the effects of robust dispersion estimation, adjustment for age, sex, and joint, and omission of each sample in turn (93 leave-one-out analyses).

We tested upregulated and downregulated genes separately for Gene Ontology (GO) term over-representation, using 11,997 annotated genes as the background (org.Hs.eg.db 3.23.1; GO.db 3.23.1). We applied BH correction across 5,086 terms in each direction. To assess enrichment without a differential-expression cutoff, we also applied Camera to the voom-transformed data (Wu and Smyth, 2012; Law et al., 2014).

Alongside the 51 network targets, we examined four gene modules: TLR2/TLR4–MyD88, NLRP3/pyroptosis, canonical NF-κB, and neutrophil-associated genes. We also used fixed marker lists and z-standardized logCPM values to calculate neutrophil, myeloid, B-cell, and T-cell scores. These scores summarize marker expression in each sample rather than estimating cell proportions. We applied BH correction to the group comparisons and included the neutrophil score as a covariate in a sensitivity analysis.

### 2.4 Docking, molecular dynamics, and MM/GBSA

We docked the six compounds to five target structures: IKKβ (4KIK), NLRP3 (7PZC), TLR4–MD2 (3FXI), CASP1 (6PZP), and IL-17A (5HI4) (Eberhardt et al., 2021; Liu et al., 2013; Hochheiser et al., 2022; Park et al., 2009). AutoDock Vina 1.2.7 settings were exhaustiveness = 16, seed = 42, and num_modes = 10. The top-ranked redocking poses had root-mean-square deviations (RMSDs) greater than 2 Å. We therefore used the docking poses as starting structures and assessed their conformations by explicit-solvent MD.

For IKKβ, we retained residues 9–663 and aligned the residue numbering across PDB, SIFTS, and UniProt. We ran three independent 100 ns simulations for each primary and mutant system in GROMACS, using AMBER99SB-ILDN for the protein, TIP3P water, and GAFF2/AM1-BCC parameters for the ligands. Simulation conditions were 300 K and 1 bar, with a 2 fs time step, particle mesh Ewald (PME) electrostatics, and 1 nm cutoffs (Abraham et al., 2015; Hollingsworth and Dror, 2018; Lindorff-Larsen et al., 2010; Wang et al., 2004; Jakalian et al., 2002).

The 15 primary systems yielded 45 trajectories: 21 for IKKβ, 12 for NLRP3, and 12 for TLR4–MD2, including apo controls for each target. A separate 100 ns IKKβ–IKK-16 trajectory provided a structural reference. We retrieved equilibration details, software versions, random seeds, and the time span of each run from the archived files.

We centered the trajectories, applied nojump processing, reconstructed periodic images, and fitted the protein backbones. For the 50–100 ns interval, we measured RMSD, root-mean-square fluctuation (RMSF), radius of gyration, solvent-accessible surface area (SASA), hydrogen bonds, distances, and contacts. We defined contacts using a 0.45 nm cutoff between heavy atoms. For each metric, we first calculated a mean within each trajectory, then averaged the three replicate means with equal weight. We recorded metrics that did not apply to apo systems as NA.

For MM/GBSA calculations, we sampled 51 frames at 0.4 ns intervals from 80 to 100 ns. We used gmx_MMPBSA with GB-OBC2 (igb = 5), dielectric constants of 1.0 and 78.5, and a salt concentration of 0.15 M (Valdés-Tresanco et al., 2021). Because the estimates exclude entropy, we used them to compare models of the same target rather than to estimate absolute binding affinities. To assess individual pocket residues, we combined virtual alanine scanning with explicit MD simulations of the I165A and D166A mutants. We defined ΔΔG as the mutant estimate minus the wild-type estimate.

To assess energy drift in the 30 trajectories used for the primary endpoint estimates, we divided the energy frames into three consecutive blocks and subtracted the first block estimate from the last. An absolute difference of ≥5 kcal/mol served as a post hoc flag for possible rearrangement (Wan et al., 2021). We checked residue-level energy contributions against the observed contacts and residue identities in the sequence. To describe the sampled poses, we selected medoid frames by pairwise ligand heavy-atom RMSD and constructed free-energy landscapes using ligand RMSD and pocket contacts.

### 2.5 Cell model, Western blotting, and ELISA

We differentiated THP-1 monocytes with PMA (5 ng/mL for 48 h), followed by a 24 h rest (Chanput et al., 2014). HKSA was prepared from commercial MRSA strain BNCC330041 (BeNa Culture Collection; lot 251030) by heating at 95 °C for 10 min; no bacterial growth was observed after inoculation into culture medium. We used HKSA (10 μg/mL for 24 h) as the inflammatory stimulus and IKK-16 (0.5 μM, 1 h pretreatment) to probe IKK pathway involvement (Duan et al., 2023; Peck et al., 2004; Waelchli et al., 2006). Published viability and activity ranges in THP-1 cells and our structural screen informed the choice of baicalein concentrations (Zhao et al., 2018; Liu et al., 2024). Western blotting compared three groups: control, HKSA, and HKSA plus 24 μM baicalein. Baicalein (Baicaoyuan, China; CAS 491-67-8; HPLC purity ≥98%) was used, and a 10 mg/mL stock solution was prepared.

We prepared whole-cell extracts and nuclear and cytoplasmic fractions in the presence of protease and phosphatase inhibitors. We separated 20 μg of protein by SDS-PAGE and transferred the proteins to PVDF membranes. We probed the membranes overnight at 4 °C with Affinity antibodies against p-IκBα (Ser32; AF2002), IκBα (AF5002), p-p65 (Ser536; AF2006), and p65 (AF5006), each diluted 1:1000. β-Actin served as the whole-cell control. Following incubation with HRP-conjugated secondary antibodies (SE134/SE131) and chemiluminescent detection, we quantified the p-IκBα/IκBα and p-p65/p65 ratios by ImageJ densitometry (n = 3) (Schneider et al., 2012). The nuclear-to-cytoplasmic p65 ratio was an exploratory measure.

For cytokine ELISA, the two unstimulated groups were control and IKK-16 alone. The HKSA-stimulated groups received no additional treatment, IKK-16, baicalein (6, 12, 24, or 48 μM), or 24 μM baicalein plus IKK-16. Each ELISA group comprised five independent experiments from three culture batches. We averaged the technical replicate wells within each experiment.

After centrifuging the supernatants at 300 × g for 10 min, we measured human IL-1β, IL-6, and TNF-α with kits EK101B, EK106, and EK182, respectively (MultiSciences, Hangzhou). We calculated concentrations (C, pg/mL) from optical density (OD) using plate-specific quadratic curves fitted to the mean readings of duplicate standards. The calibration curves and standard ranges were: IL-1β, C = 7.716·OD² + 20.272·OD + 0.5275 (R² = 0.9973; 0–80 pg/mL); IL-6, C = 0.5599·OD² + 39.067·OD + 3.1522 (R² = 0.9936; 0–120 pg/mL); and TNF-α, C = 32.194·OD² + 275.45·OD + 3.9883 (R² = 0.9964; 0–800 pg/mL).

We report means ± SD, with n denoting independent experiments. We compared groups by one-way ANOVA followed by Bonferroni-adjusted pairwise tests (*P < 0.05, **P < 0.01, ***P < 0.001, ****P < 0.0001). For each cytokine, we expressed inhibition relative to the HKSA-induced increase and tested for a trend across the baicalein concentrations in the ELISA series. To assess whether IKK-16 pretreatment altered the effect of 24 μM baicalein in HKSA-stimulated cells, we calculated the difference between two contrasts: [(HKSA + baicalein + IKK-16) − (HKSA + IKK-16)] − [(HKSA + baicalein) − HKSA]. We derived the 95% confidence interval from the independent-group variances.

### 2.6 Exploratory antibacterial assays using commercial MRSA BNCC330041

The commercial MRSA reference strain BNCC330041 (Staphylococcus aureus subsp. aureus Rosenbach; BeNa Culture Collection; lot 251030) was revived from −80 °C glycerol stocks and used within three passages. Cultures were adjusted from 0.5 McFarland to ≈5×10⁵ CFU/mL and grown at 37 °C with shaking at 180 rpm. Single-concentration assays compared Control, baicalein 24 μM, and SHXD powder 125 μg/mL by plating and live/dead staining. A separate three-plate-per-arm gradient tested 16, 32, and 64 μg/mL baicalein. CFU/mL=colony count×10⁶; no-colony plates were <1×10⁶ CFU/mL. Plate counts used Welch tests; the gradient was descriptive. These assays were not designed to define minimum inhibitory or bactericidal concentrations.

## 3. Results

### 3.1 SHXD chemical records and candidate inflammatory targets

Published chemical profiles documented 58 SHXD constituents and 98 rat plasma records; most reported mass errors were within ±20 ppm (Supplementary Figures S1 and S2). In the herb–compound–target–pathway network, berberine, baicalein, and emodin ranked highly by centrality (Supplementary Figure S12). The network linked SHXD constituents to inflammatory targets including RELA, IL1B, IL6, NLRP3, TLR4, CASP1, and IKBKB.

### 3.2 Inflammatory gene expression and network targets in PJI

Principal component analysis suggested partial separation of samples from PJI (n = 53) and aseptic loosening (n = 40) (Figure 2A). Of 13,619 genes tested, 1,223 had higher expression in PJI and 261 had lower expression at the strict differential-expression thresholds (BH FDR < 0.05 and |log2FC| > 1; Figure 2B).

A robust quasi-likelihood F-test recovered the same set of genes. After adjustment for age, sex, and joint, 1,094 genes were strictly upregulated and 119 strictly downregulated; log fold changes correlated closely with the unadjusted estimates (r = 0.9698). Across 93 leave-one-out analyses, correlations with the original effect estimates ranged from 0.9978 to 0.9999, and 79.7% of genes in the original strict set remained significant in every analysis.

Genes with higher expression in PJI were enriched for responses to bacteria, cytokine signaling, and leukocyte chemotaxis. Genes with lower expression were enriched for neutral-lipid and acylglycerol metabolism (Figures 2C and 2D). Camera gene-set analysis also detected enrichment of inflammatory processes without applying the differential-expression cutoff used in the over-representation analysis.

Consistent with the enrichment of leukocyte chemotaxis genes, neutrophil and myeloid marker scores were higher in PJI than in aseptic loosening (mean differences, 1.3392 and 0.9595; BH FDR = 2.51 × 10⁻¹⁶ and 4.56 × 10⁻⁸, respectively; Figures 2E and 2F). B-cell marker scores did not differ significantly.

Of the 51 network targets, 45 were testable in the patient dataset. Expression was higher in PJI for 42 of these 45 targets; 33 met the FDR threshold of 0.05, and 28 met both criteria for strict upregulation. None was strictly downregulated. The 31-gene set from Masters et al. (2022) showed a similar pattern: all 27 detectable genes had higher expression in PJI, and 22 were strictly upregulated.

Strictly upregulated genes included IL1B (log2FC = 5.34), CXCL8 (4.39), IL6 (3.70), TLR2 (2.30), and MYD88 (1.01). NLRP3 and TLR4 met the FDR criterion but not the fold-change threshold (|log2FC| > 1). Despite the increased expression of inflammatory genes, IKBKB transcript abundance did not differ detectably between groups (log2FC = −0.07, FDR = 0.710; Supplementary Figure S11). Table 2 summarizes upregulation across the four prespecified modules.

### 3.3 Docking and comparison of modeled IKKβ pocket interactions

To compare SHXD constituents at the protein level, we docked six compounds against five targets (Figure 1B). In every redocking test, the top-ranked pose differed from the reference by more than 2 Å RMSD (Supplementary Figure S13). We therefore compared pocket contacts and endpoint energies using replicated molecular dynamics (MD) simulations rather than docking ranks.

The primary MD dataset comprised 45 trajectories across targets. In the IKKβ simulations, five compounds retained pocket contacts. Their entropy-free MM/GBSA estimates (mean ± SD, kcal/mol) were −32.82 ± 3.51 for baicalein, −31.18 ± 2.59 for wogonin, −33.48 ± 3.96 for oroxylin A, −30.41 ± 2.80 for apigenin, and −30.57 ± 2.47 for berberine (Figure 1C). The mean ± SD ranges overlapped, providing no clear energetic basis for ranking these five ligands within the IKKβ model. NLRP3 and TLR4–MD2 served as exploratory comparators.

### 3.4 IKKβ pocket dynamics, baicalein poses, and residue-specific effects

We checked the time interval covered by each trajectory and accounted for periodic images before comparing ligands across replicates. Three of 30 primary trajectories assessed for endpoint-energy drift met the post hoc threshold for absolute drift (≥5 kcal/mol). Two were baicalein replicates, with the energy increasing in one and decreasing in the other.

Although the five ligands had similar endpoint energies, their contact patterns and effects on pocket flexibility differed. Relative to the apo protein, oroxylin A produced the largest decrease in pocket fluctuations (ΔRMSF), whereas apigenin increased them. Contact occupancy was 1.00 for I165 with every ligand and ranged from 0.64 to 1.00 for D166 (Figures 3E and 3F). Van der Waals interactions dominated the MM/GBSA estimates; for berberine, polar solvation offset the electrostatic contribution (Figure 3G).

Baicalein ranked highly in the compound network and maintained contacts in the simulated IKKβ pocket. We examined its pose in more detail. Free-energy landscapes related ligand RMSD to the number of pocket contacts, and the contact map showed a recurring binding geometry in the ATP pocket (Figures 3A–D).

The medoid of 51 frames from the first baicalein–IKKβ trajectory occurred at 88.4 ns. This frame had the smallest mean ligand RMSD relative to the other frames and was used to examine the contacts shown in Figures 4A–C.

In this frame, E61, M65, K44, I165, and D166 lay within 3.5 Å of baicalein, and seven additional residues lay within 5 Å. The E61 carboxyl group was 2.54 and 2.61 Å from baicalein phenolic groups; this polar contact was present in 34 of 51 frames. I165 and D166 contacted baicalein on the hinge side of the pocket (Figures 4B and 4C).

The IKK-16 and baicalein poses overlapped in the ATP pocket (Figures 4C–E). In explicit MD simulations of the mutants (Figure 4F), the change in estimated endpoint energy from wild type to I165A (ΔΔG) was +6.46 kcal/mol for baicalein, +5.98 for oroxylin A, and +7.36 for berberine. For wogonin and apigenin, this positive shift was smaller or not reproduced. D166A instead lowered the estimates for baicalein (ΔΔG = −4.94 kcal/mol) and apigenin (−3.28 kcal/mol). Thus, the modeled effect of a substitution depended on the ligand and the residue.

### 3.5 Baicalein reduces HKSA-induced IκBα and p65 phosphorylation

We next asked whether baicalein affected phosphorylation of IκBα and p65 in HKSA-stimulated THP-1 macrophages. HKSA increased p-IκBα/IκBα from 0.265 ± 0.026 to 0.965 ± 0.022 and p-p65/p65 from 0.124 ± 0.004 to 0.775 ± 0.003 (both P < 0.001 vs. unstimulated control; Figures 5A–C). With 24 μM baicalein, the ratios fell to 0.513 ± 0.042 and 0.381 ± 0.012, respectively (both P < 0.001 vs. HKSA alone), with consistent reductions across the three replicates.

In an exploratory analysis of p65 distribution, the nuclear-to-cytoplasmic p65 signal ratio rose from 0.232 ± 0.013 in controls to 3.822 ± 0.139 after HKSA stimulation and fell to 1.005 ± 0.080 with baicalein (Figures 5D–F).

### 3.6 Cytokine release with baicalein and IKK-16

HKSA increased IL-1β, IL-6, and TNF-α release, and baicalein reduced release of all three cytokines across the 6–48 μM range (Figures 5G–I). At 24 μM baicalein, the measured concentrations were 8.92 ± 0.24 pg/mL for IL-1β, 17.31 ± 0.37 pg/mL for IL-6, and 170.99 ± 3.79 pg/mL for TNF-α. These values correspond to reductions of 66.0%, 53.8%, and 63.5%, respectively, in the HKSA-induced increases (all P < 0.001 vs. HKSA alone). IKK-16 also reduced cytokine release. Among HKSA-stimulated cells pretreated with IKK-16, adding 24 μM baicalein produced no statistically significant further reduction (all Bonferroni-adjusted P > 0.05). For all three cytokines, the difference-in-differences estimates were positive: the observed reduction with baicalein was smaller with IKK-16 pretreatment than without it.

### 3.7 Exploratory antibacterial findings in commercial MRSA

In a separate assay with commercial MRSA, normalized plate-count survival was lower with baicalein or SHXD than in controls (three biological replicates per group). Images from both treatment groups also showed more red-stained spots per field, the readout for dead bacteria (three fields per group). The estimated viable fraction by staining was approximately 17% with baicalein (Figures 6A–D). In an independent concentration series, plate-count survival was 93.08% and 73.68% of the concurrent control at 16 and 32 μg/mL baicalein, respectively. No colonies were detected on any plate at 64 μg/mL (<1 × 10⁶ CFU/mL; <0.15% of control survival; Figure 6E). Plate counts alone do not distinguish growth inhibition from killing.

## 4. Discussion

### 4.1 Inflammatory gene expression at the implant interface

The inflammatory signature at the implant interface helps explain why we examined NF-κB signaling in macrophages. Of 51 network targets linked to SHXD, 28 were upregulated in PJI. Expression of IL1B, CXCL8, and IL6 was markedly higher than in aseptic loosening, whereas IKBKB transcript abundance did not differ significantly between groups. This contrast directed attention to activity within the pathway, which we assessed by measuring phosphorylation of IκBα and p65.

### 4.2 Baicalein, the IKKβ pocket, and macrophage signaling

The five candidate ligands had similar endpoint energy estimates but differed in how they contacted the IKKβ pocket. For baicalein, the recurring contact with E61 and the shift in estimated energy after I165A substitution identified specific interactions for follow-up. D166A shifted the estimate in the opposite direction, illustrating why frequent contact with a residue does not by itself predict the energetic effect of its substitution. The overlap between the modeled poses of baicalein and IKK-16 suggested a way to examine the cellular response under IKK inhibition.

In HKSA-stimulated macrophages, baicalein lowered IκBα and p65 phosphorylation, reduced the nuclear-to-cytoplasmic p65 ratio, and decreased release of all three cytokines. The additional reduction in cytokine release associated with baicalein was smaller in HKSA-stimulated cells pretreated with IKK-16 than in HKSA-stimulated cells without IKK-16 pretreatment. This pattern is consistent with overlapping effects on IKK/NF-κB signaling (Figure 7). Redox-dependent regulation of NF-κB transactivation has also been reported for baicalein (Patwardhan et al., 2016), so a cellular response involving this pathway need not arise from direct binding to IKKβ.

Because the macrophages were stimulated with heat-killed bacteria, the reduction in cytokine release reflects a host-cell response rather than inhibition of bacterial growth. In the separate assay with live MRSA, baicalein also reduced plate counts. The whole decoction showed activity in that assay, but its chemical fingerprint and baicalein content were not measured, leaving the contribution of individual constituents unresolved.

### 4.3 Limitations and priorities for further study

Two questions remain about the host response. First, the implant-interface samples came from a single mixed-cell cohort; an independent cohort would help establish how consistently the inflammatory signature occurs across patients. Second, cytokine release was measured across baicalein concentrations, whereas the phosphorylation measurements used one concentration and the p65 fractionation analysis was exploratory. Measuring viability and phosphorylation across the same concentration range, with fraction-specific controls for p65, would help relate the cytokine response to changes in signaling.

For the structural hypothesis, finite sampling and the omission of entropy limit the interpretation of endpoint energies. Kinase activity assays, biophysical binding measurements, and intracellular target-engagement studies could test whether baicalein acts directly on IKKβ. The antibacterial findings likewise warrant standardized concentration–response studies to determine minimum inhibitory and bactericidal concentrations.

## 5. Conclusions

Baicalein reduced IκBα and p65 phosphorylation and proinflammatory cytokine release in HKSA-stimulated macrophages. These cellular effects are relevant to the inflammatory gene expression observed at the infected implant interface. The IKKβ pocket contacts identified in simulations provide a specific starting point for testing whether baicalein engages this kinase.

## 6. Declarations

Ethics approval and consent to participate. The original studies obtained ethics approval and participant consent for the public transcriptomic data. The present study used commercial THP-1 cells, commercial MRSA strain BNCC330041, and public datasets. It involved no new recruitment or sampling, no identifiable information, and no animal experiments. No new human-subjects review was required. Use of the strain was limited to in vitro work and followed supplier documentation and biosafety requirements.

Data and code availability. GEO and PDB accession identifiers and the cited references identify the public data sources. Processed data, figure-source data, analysis and quality-control scripts, structural-model documentation, topology files, and machine-learning summaries are available at https://github.com/mbc828/Computational-Biology. Raw WB, ELISA, and antibacterial assay records accompany the submission as source-data files. Because of their size, the complete MD trajectories are available on reasonable request.

Author contributions. Baichuan Mu contributed to conceptualization, methodology, investigation, data curation, and original-draft writing. Wei Guo contributed to conceptualization, methodology, funding acquisition, data curation, and original-draft writing. Sheng Wang, Ruiqi Wang, Wenlong Yan, and Xicheng Duan contributed to investigation, data curation, and validation. Qingwei Jia and Yinzhong Chen contributed to supervision, project administration, funding acquisition, and review and editing. All authors reviewed and approved the final manuscript and take responsibility for the integrity of its content.

Funding. This work was supported by the Shandong Provincial Medical and Health Science and Technology Development Plan (202304071411, 202509041203).

Competing interests. The authors declare no financial or personal relationships that could constitute a conflict of interest in relation to this work.

## Declaration of generative AI and AI-assisted technologies in the manuscript preparation process

During the preparation of this work the authors used Kimi (Moonshot AI) to assist with language editing, data organization, and analysis-code preparation. After using this tool, the authors reviewed and edited the content as needed and take full responsibility for the content of the published article.

## References

Abraham, M.J., Murtola, T., Schulz, R., et al. (2015) 'GROMACS: High performance molecular simulations through multi-level parallelism from laptops to supercomputers', SoftwareX, 1–2, pp. 19–25. doi:10.1016/j.softx.2015.06.001.

Chanput, W., Mes, J.J. and Wichers, H.J. (2014) 'THP-1 cell line: an in vitro cell model for immune modulation approach', International Immunopharmacology, 23(1), pp. 37–45.

Duan, T., Feng, Y., Du, Y., et al. (2023) 'USP3 plays a critical role in the induction of innate immune tolerance', EMBO Reports, 24, e57828. doi:10.15252/embr.202357828.

Eberhardt, J., Santos-Martins, D., Tillack, A.F. and Forli, S. (2021) 'AutoDock Vina 1.2.0: New docking methods, expanded force field, and Python bindings', Journal of Chemical Information and Modeling, 61(8), pp. 3891–3898. doi:10.1021/acs.jcim.1c00203.

Hayden, M.S. and Ghosh, S. (2012) 'NF-κB, the first quarter-century: remarkable progress and outstanding questions', Genes & Development, 26(3), pp. 203–234.

Hochheiser, I.V., Pilsl, M., Hagelueken, G., et al. (2022) 'Structure of the NLRP3 decamer bound to the cytokine release inhibitor CRID3', Nature, 604(7904), pp. 184–189. doi:10.1038/s41586-022-04467-w.

Hollingsworth, S.A. and Dror, R.O. (2018) 'Molecular dynamics simulation for all', Neuron, 99(6), pp. 1129–1143. doi:10.1016/j.neuron.2018.08.011.

Huang, Z., Zhao, Z., Shi, H., et al. (2025) 'Sanhuang Xiexin Decoction ameliorates lipid disorders in obese mice via inducing browning of white adipose tissue and activating brown adipose tissue', Chinese Medicine, 20, 60. doi:10.1186/s13020-025-01111-3.

Jakalian, A., Jack, D.B. and Bayly, C.I. (2002) 'Fast, efficient generation of high-quality atomic charges. AM1-BCC model: II. Parameterization and validation', Journal of Computational Chemistry, 23(16), pp. 1623–1641. doi:10.1002/jcc.10128.

Law, C.W., Chen, Y., Shi, W. and Smyth, G.K. (2014) 'voom: Precision weights unlock linear model analysis tools for RNA-seq read counts', Genome Biology, 15(2), R29. doi:10.1186/gb-2014-15-2-r29.

Li, C.Y., Hou, Y.C., Lee Chao, P.D., Shia, C.S., Hsu, I.C. and Fang, S.H. (2010) 'Potential ex vivo immunomodulatory effects of San-Huang-Xie-Xin-Tang and its component herbs on mice and humans', Journal of Ethnopharmacology, 127(2), pp. 292–298. doi:10.1016/j.jep.2009.11.006.

Lindorff-Larsen, K., Piana, S., Palmo, K., et al. (2010) 'Improved side-chain torsion potentials for the Amber ff99SB protein force field', Proteins, 78(8), pp. 1950–1958. doi:10.1002/prot.22711.

Liu, S., Misquitta, Y.R., Olland, A., et al. (2013) 'Crystal structure of a human IκB kinase β asymmetric dimer', Journal of Biological Chemistry, 288(31), pp. 22758–22767. doi:10.1074/jbc.M113.482596.

Liu, Y., Cao, F., Shi, M., et al. (2024) 'Investigation of the mechanism of baicalein in the treatment of periodontitis based on network pharmacology, molecular docking and experimental validation', BMC Oral Health, 24. doi:10.1186/s12903-024-04740-6.

Masters, T.L., Bhagwate, A.V., Dehankar, M.K., et al. (2022) 'Human transcriptomic response to periprosthetic joint infection', Gene, 825, 146400. doi:10.1016/j.gene.2022.146400.

Park, B.S., Song, D.H., Kim, H.M., et al. (2009) 'The structural basis of lipopolysaccharide recognition by the TLR4–MD-2 complex', Nature, 458(7242), pp. 1191–1195. doi:10.1038/nature07830.

Patwardhan, R.S., Sharma, D., Thoh, M., Checker, R. and Sandur, S.K. (2016) 'Baicalein exhibits anti-inflammatory effects via inhibition of NF-κB transactivation', Biochemical Pharmacology, 108, pp. 75–89. doi:10.1016/j.bcp.2016.03.013.

Peck, O.M., Williams, D.L., Breuel, K.F., et al. (2004) 'Differential regulation of cytokine and chemokine production in lipopolysaccharide-induced tolerance and priming', Cytokine, 26(5), pp. 202–208. doi:10.1016/j.cyto.2004.02.011.

Robinson, M.D. and Oshlack, A. (2010) 'A scaling normalization method for differential expression analysis of RNA-seq data', Genome Biology, 11(3), R25. doi:10.1186/gb-2010-11-3-r25.

Robinson, M.D., McCarthy, D.J. and Smyth, G.K. (2010) 'edgeR: a Bioconductor package for differential expression analysis of digital gene expression data', Bioinformatics, 26(1), pp. 139–140. doi:10.1093/bioinformatics/btp616.

Schneider, C.A., Rasband, W.S. and Eliceiri, K.W. (2012) 'NIH Image to ImageJ: 25 years of image analysis', Nature Methods, 9(7), pp. 671–675. doi:10.1038/nmeth.2089.

Shih, Y.T., Wu, D.C., Liu, C.M., Yang, Y.C., Chen, I.J. and Lo, Y.C. (2007) 'San-Huang-Xie-Xin-Tang inhibits Helicobacter pylori-induced inflammation in human gastric epithelial AGS cells', Journal of Ethnopharmacology, 112(3), pp. 537–544. doi:10.1016/j.jep.2007.04.015.

Subramanian, A., Narayan, R., Corsello, S.M., Peck, D.D., Natoli, T.E., Lu, X., et al. (2017) 'A Next Generation Connectivity Map: L1000 Platform and the First 1,000,000 Profiles', Cell, 171(6), pp. 1437–1452.e17. doi:10.1016/j.cell.2017.10.049.

Swanson, K.V., Deng, M. and Ting, J.P.Y. (2019) 'The NLRP3 inflammasome: molecular activation and regulation to therapeutics', Nature Reviews Immunology, 19(8), pp. 477–489. doi:10.1038/s41577-019-0165-0.

Tande, A.J. and Patel, R. (2014) 'Prosthetic joint infection', Clinical Microbiology Reviews, 27(2), pp. 302–345. doi:10.1128/CMR.00111-13.

Valdés-Tresanco, M.S., Valdés-Tresanco, M.E., Valiente, P.A., et al. (2021) 'gmx_MMPBSA: A new tool to perform end-state free energy calculations with GROMACS', Journal of Chemical Theory and Computation, 17(10), pp. 6281–6291. doi:10.1021/acs.jctc.1c00645.

Waelchli, R., Bollbuck, B., Bruns, C., et al. (2006) 'Design and preparation of 2-benzamido-pyrimidines as inhibitors of IKK', Bioorganic & Medicinal Chemistry Letters, 16(1), pp. 108–112.

Wang, J., Wolf, R.M., Caldwell, J.W., et al. (2004) 'Development and testing of a general amber force field', Journal of Computational Chemistry, 25(9), pp. 1157–1174. doi:10.1002/jcc.20035.

Wan, S., Sinclair, R.C. and Coveney, P.V. (2021) 'Uncertainty quantification in classical molecular dynamics', Philosophical Transactions of the Royal Society A, 379(2197), 20200082. doi:10.1098/rsta.2020.0082.

Wu, D. and Smyth, G.K. (2012) 'Camera: a competitive gene set test accounting for inter-gene correlation', Nucleic Acids Research, 40(17), e133. doi:10.1093/nar/gks461.

Wu, X., Fu, S., Jiang, M., Wang, J., Tang, H., Fang, C., Li, W. and Fu, C. (2022) 'Sanhuang Xiexin decoction ameliorates DSS-induced colitis in mice by regulating intestinal inflammation, intestinal barrier, and intestinal flora', Journal of Ethnopharmacology, 297, 115537. doi:10.1016/j.jep.2022.115537.

Zhao, T., Tang, H., Xie, L., Zheng, Y., Ma, Z., Sun, Q. and Li, X. (2019) 'Scutellaria baicalensis Georgi. (Lamiaceae): a review of its traditional uses, botany, phytochemistry, pharmacology and toxicology', Journal of Pharmacy and Pharmacology, 71(9), pp. 1353–1369. doi:10.1111/jphp.13129.

Zhao, X., Qu, J., Liu, X., et al. (2018) 'Baicalein suppress EMT of breast cancer by mediating tumor-associated macrophages polarization', American Journal of Cancer Research, 8(8), pp. 1528–1540.

## Figure Legends

Figure 1. Study workflow, docking scores, and IKKβ endpoint energy estimates. (A) Network pharmacology links SHXD chemical records with PJI evidence to identify compounds for structural comparison and baicalein for subsequent experiments. (B) Vina scores for six compounds against five targets. (C) Entropy-free MM/GBSA estimates for five candidates and the supplementary compound emodin in the IKKβ pocket (80–100 ns). Points represent individual trajectories; diamonds and error bars show the mean and SD, respectively (n = 3). Supplementary Figures S12 and S13 show the networks, centrality measures, and redocking quality checks.

Figure 2. Gene expression at the implant interface in PJI and aseptic loosening. (A) PCA of 53 PJI samples and 40 AF samples. (B) Volcano plot of 13,619 genes. At the strict thresholds of BH FDR < 0.05 and |log2FC| > 1, 1,223 genes were upregulated and 261 were downregulated. (C, D) Significant GO biological process terms. Point area represents gene overlap, and color represents −log10(BH FDR). The query sets contained 1,036 and 242 genes, respectively, with a background of 11,997 genes and 5,086 terms tested in each direction. (E, F) Neutrophil and myeloid marker scores. Points represent individual patients; bars show the mean ± SD. Supplementary Figure S11 shows the gene-level modules.

Figure 3. Baicalein free-energy landscapes and structural and energetic fingerprints of the candidates. (A, B) Two- and three-dimensional free-energy landscapes based on ligand RMSD and pocket contacts, pooled from three baicalein–IKKβ trajectories (50–100 ns) and capped at 8 kBT. (C) Representative complex. The protein is gray, the ligand is colored, and residues within 4.5 Å of the ligand are orange. (D) Residue contacts averaged across three replicates, with the top 12 labeled. (E) Per-residue ΔRMSF (holo − apo). (F) Contact occupancy at 0.45 nm; dots mark contacts conserved across all three replicates. (G) MM/GBSA energy components (mean ± SD, n = 3); the black line indicates ΔG. Supplementary Figure S8 shows all six compounds.

Figure 4. Baicalein–IKKβ poses, comparison with IKK-16, and mutant MD simulations. (A) Medoid of the first baicalein trajectory (88.4 ns). (B) Close-up of the ATP pocket showing Glu61 and Ile165. (C) Baicalein in the pocket. (D) Medoid of the IKK-16 reference trajectory (92.0 ns). (E) Overlay of baicalein (magenta) and IKK-16 (cyan). (F) Entropy-free MM/GBSA ΔΔG (mutant − wild type) for I165A and D166A. Labels indicate mean values in kcal/mol (n = 3 trajectories per system).

Figure 5. Effects of baicalein on NF-κB readouts and cytokines in HKSA-stimulated THP-1 macrophages. (A) Whole-cell blots. (B, C) Ratios of p-IκBα/IκBα and p-p65/p65. (D) Nuclear and cytoplasmic blots. (E, F) p65 densitometry and distribution. For panels A–F, the lane order is Control, HKSA + baicalein, and HKSA; quantitative data are shown as mean ± SD (n = 3). Nuclear and cytoplasmic p65 signals were measured on the same membrane without cross-normalization to fraction-specific controls. (G–I) IL-1β, IL-6, and TNF-α concentrations (pg/mL; n = 5 independent experiments from three batches). BAI denotes baicalein; values in parentheses are concentrations in μM. Groups marked ‘+’ contain HKSA. One-way ANOVA with Bonferroni correction: **P < 0.01, ***P < 0.001, ****P < 0.0001; ns, not significant.

Figure 6. Exploratory antibacterial observations for SHXD and baicalein (BNCC330041). (A) Spread plates (Control, baicalein 24 μM, SHXD 125 μg/mL). (B) Control-normalized survival (%CFU; n=3 biological replicates per group; Welch test, **P<0.01; formula descriptive). (C) Live/dead staining (green live, red dead; formula red channel only). (D) Dead red spots/field (R>80, area≥6 pixels; n=3 fields per group; Control 0 detected; Welch test, *P<0.05; ns, not significant; baicalein viability≈17%). (E) Independent baicalein gradient (16,32,64 μg/mL; n=3 plates, mean±SD, descriptive); CFU/mL=colonies×10⁶. No colonies were detected on any plate at 64 μg/mL (<1×10⁶ CFU/mL; <0.15% survival). Culture: ≈5×10⁵ CFU/mL in CAMHB/TSB, 37 °C, 180 rpm; ≤3 passages. Minimum inhibitory and bactericidal concentrations were not determined.

Figure 7. Integrated mechanism of baicalein-associated attenuation of HKSA-induced macrophage inflammation and the IKKβ structural hypothesis. HKSA (10 μg/mL) activates pattern-recognition signaling through TLR2/NOD and MyD88, leading to IKKβ-associated IκBα phosphorylation, p65 activation and nuclear translocation, NF-κB transcription, and cytokine release. Dark-blue arrows indicate canonical pathway flow; green denotes the measured baicalein-associated reduction; light blue denotes IKK-16 pathway inhibition; and gold dashed elements denote computational or exploratory observations. Baicalein (24 μM) reduced the p-IκBα/IκBα and p-p65/p65 ratios (WB, n = 3) and lowered HKSA-induced IL-1β, IL-6, and TNF-α release by 53.8–66.0% (ELISA, n = 5). The structural panel summarizes shared ATP-pocket occupancy and ligand-dependent I165A responses from docking, MD, and entropy-free MM/GBSA estimates; these are structural hypotheses rather than evidence of direct binding. The nuclear/cytoplasmic p65 ratio is exploratory, and the additional reduction with baicalein was smaller after IKK-16 pretreatment.

## Tables

Table 1. Data sources and their roles in the analysis.

| Data type | Source and scale | Purpose in this study | Analytical role |
| --- | --- | --- | --- |
| Chemical records | Huang et al. (2025); 58 formula records and 98 plasma records | Identify candidate constituents | Compare constituents reported in the formula with compounds detected in rat plasma after dosing |
| Patient transcriptomic data | GSE255786; 40 AF and 53 PJI samples | Describe disease-associated expression differences | Compare gene expression in mixed-cell samples from the implant interface |
| Prespecified downstream analyses | Network targets, gene modules, and five external cohorts | Examine prespecified targets and modules | Interpret each external cohort in its own clinical context |
| Structural simulations | 15 systems and 45 active trajectories; additional mutant and IKK-16 systems | Describe conformations, contacts, and between-replicate differences | Compare ligand conformations, contacts, and pocket residues within each structural model |
| Endpoint energies | 10 primary systems in triplicate; three supplementary emodin trajectories | Descriptive within-target comparison | Estimate entropy-free endpoint energies from the simulation trajectories; reanalysis does not add independent replicates |

Table 2. Upregulated genes in the prespecified inflammatory and immune modules.

| Module | Detected / prespecified | Upregulated / prespecified | Genes meeting the upregulation criteria |
| --- | --- | --- | --- |
| TLR2/TLR4–MyD88 | 7/7 | 3/7 | LY96, MYD88, TLR2 |
| NLRP3/pyroptosis | 7/7 | 2/7 | CASP1, IL1B |
| Canonical NF-κB | 9/9 | 5/9 | CXCL8, IL1B, IL6, NFKBIA, TNF |
| Neutrophil-associated | 6/6 | 1/6 | S100A8 |

## Figures

![Figure 01](../02_figures/main/Figure_01.png)

![Figure 02](../02_figures/main/Figure_02.png)

![Figure 03](../02_figures/main/Figure_03.png)

![Figure 04](../02_figures/main/Figure_04.png)

![Figure 05](../02_figures/main/Figure_05.png)

![Figure 06](../02_figures/main/Figure_06.png)

![Figure 07](../02_figures/main/Figure_07.png)
