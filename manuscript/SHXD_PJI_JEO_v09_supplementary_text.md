<!-- JEO final manuscript v09 — Supplementary Information; source DOCX SHA-256: 394ea3328d5aa6d1ed4fff5579d567a570ba59977d2f105d371982e1ecf6f87e -->

# Supplementary Information

Baicalein attenuates inflammation in macrophages stimulated with heat-killed Staphylococcus aureus: evidence from patient transcriptomics, molecular simulations, and cell-based assays

Citations follow the author–year style of the main manuscript. This file contains Appendices A–I, nine supplementary tables, and 17 supplementary figures.

## Appendix A. Explicit mutant MD and supplementary structural analyses

### A.1 Explicit mutant MD, supplementary coptisine systems, and the IKK-16 structural reference

Explicit mutant MD rescoring covered eight systems in triplicate (Table A1-1). Among the five I165A ligands, baicalein (ΔΔG +6.46 kcal/mol), oroxylin A (+5.98), and berberine (+7.36; between-trajectory SD 12.41) were directionally concordant with the virtual alanine scan. Wogonin was concordant but showed a weak effect (+0.61), whereas apigenin showed little change (+0.07). Coptisine showed apparently weaker binding (I165A ΔΔG +3.46; mutant −23.87±0.80 versus wild type −27.33±2.61 kcal/mol). Both D166A systems changed negatively (baicalein −4.94; apigenin −3.28), indicating apparently stronger binding after mutation. These results describe ligand-specific structural responses to site mutation; candidate contact-region interpretation is presented in Sections 3.4 and 4.2 of the main manuscript.

The single 100 ns IKK-16–IKKβ trajectory yielded an MM/GBSA estimate of −35.66±4.50 kcal/mol (51 frames; between-frame SD), with interfacial minimum distances of 0.162–0.234 nm. This result was used to compare pocket occupancy and contact geometry between baicalein and a known inhibitor. Because only one trajectory was available, it was excluded from between-trajectory statistical comparisons of triplicate candidate compounds.

Table A1-1. Explicit mutant MD rescoring (eight systems, n=3, mean±between-trajectory sample SD; 51 frames, 80–100 ns, entropy-free MM/GBSA; ΔΔG = mutant − wild type).

| System | Mutant ΔG (kcal/mol) | Wild-type ΔG (kcal/mol) | ΔΔG (kcal/mol) | Virtual alanine-scan expectation | Directional concordance |
| --- | --- | --- | --- | --- | --- |
| I165A—Baicalein | −26.36±6.76 | −32.82±3.51 | +6.46 | +2.04~+2.90 | Concordant (larger magnitude) |
| I165A—Oroxylin A | −27.50±1.84 | −33.48±3.96 | +5.98 | +2.04 | Concordant (larger magnitude) |
| I165A—Berberine | −23.21±12.41 | −30.57±2.47 | +7.36 | +2.04~+2.90 | Same direction; high dispersion |
| I165A—Wogonin | −30.57±0.36 | −31.18±2.59 | +0.61 | +2.04~+2.90 | Same direction; small magnitude |
| I165A—Apigenin | −30.34±4.01 | −30.41±2.80 | +0.07 | +2.52 | Not concordant (restabilized after relaxation) |
| I165A—Coptisine | −23.87±0.80 | −27.33±2.61 | +3.46 | Not included in the virtual alanine-scan panel | Same direction (independent calculation) |
| D166A—Baicalein | −37.76±0.28 | −32.82±3.51 | −4.94 | −0.30 to +2.16 (variable) | Opposite (apparent stronger binding) |
| D166A—Apigenin | −33.69±2.50 | −30.41±2.80 | −3.28 | −0.30 to +2.16 (variable) | Opposite (apparent stronger binding) |

![Figure A1 1](../02_figures/supplementary/Figure_A1_1.png)

Figure A1-1. Multidimensional computational profile of six IKKβ ligands including coptisine (descriptive). Six independently normalized axes are shown (outer = stronger). The coptisine I165 anchoring-dependence axis uses explicit mutant MD (ΔΔG = +3.46 kcal/mol, n = 3); the remaining structural axes follow the corresponding system definitions for −ΔRMSF, RMSD and contact occupancy.

Matched-protocol MM/GBSA estimates for triplicate 100 ns coptisine WT trajectories were −27.33±2.61 kcal/mol, lower in absolute magnitude than the range for the five IKKβ compounds (−30.41 to −33.48 kcal/mol). This is a supplementary result for the 16th system and was not included in the main-text ranking of five compounds.

Full-length structural analyses of coptisine WT/I165A each included three independent 0–100 ns trajectories, totaling 251 frames at 400 ps intervals. Full-length I165A trajectories agreed with 21 matched checks from the final 20 ns window. WT and I165A arose from different construct backgrounds and were compared descriptively; replicate labels were not treated as statistical pairs.

Full-length results showed that minimum distance between residue-165 side-chain heavy atoms and coptisine increased from 0.3688±0.0074 nm in WT to 0.4684±0.0380 nm in I165A, while side-chain contact occupancy decreased from 99.2±0.8% to 47.5±25.0%. Directions were concordant between the full-length and final 20 ns windows, and all three same-label descriptions were directionally consistent but unpaired. Total protein–ligand contact pairs changed from 508.0±48.3 to 495.9±31.5, although only 2/3 same-label comparisons decreased over the full length. Ligand RMSD directions were opposite between the full-length and late-window analyses. Whole-residue Ile/Ala165 contact occupancy remained 94.4±1.1% in I165A, indicating that backbone/whole-residue proximity was largely preserved while close side-chain contacts decreased. These metrics support weakened local side-chain contacts/packing and pocket rearrangement, not consistent global dissociation.

Mean Cα RMSF across nine pocket residues was 0.138±0.023 nm for WT and 0.561±0.081 nm for I165A. Given the different construct backgrounds, this metric is a descriptive structural observation. MM/GBSA results for the common 80–100 ns window were −27.33±2.61 kcal/mol for WT and −23.87±0.80 kcal/mol for I165A, giving ΔΔG (I165A−WT) of +3.46±1.99 kcal/mol. All mean±SD values are descriptive statistics across the time-averaged values of three computational replicates.

![Figure A1 2](../02_figures/supplementary/Figure_A1_2.png)

Figure A1-2. Full-length 0–100 ns structural time courses for coptisine WT/I165A. Thin lines denote individual simulation replicates, thick lines triplicate means, shaded areas between-replicate SD, and dashed lines 80 ns. WT and I165A represent different construct backgrounds and are compared descriptively.

![Figure A1 3](../02_figures/supplementary/Figure_A1_3.png)

Figure A1-3. Full-length pocket contacts, Cα RMSF and residue-165 side-chain distance. Bars show triplicate means, error bars between-replicate SD, and points individual simulation replicates (n = 3). Contact occupancy is defined at the whole-residue level, whereas residue-165 distance and side-chain contact metrics use side-chain heavy atoms; these definitions are not interchangeable.

## Appendix B. Supplementary analytical methods and data notes

B.1. Single-cell analyses included five tissue-derived and three blood-derived target–sample combinations. Perturbations without valid outgoing target-gene edges were excluded from statistical summaries. Results were used for candidate generation and mechanistic-hypothesis organization.

B.2. Boolean networks evaluated the influence of coding rules on outputs. GNN and rule-based ADMET analyses served as methodological supplements, and descriptor-compatibility analyses and AutoDock Vina results were reported separately. These outputs were not included in the main-text quantitative ranking.

B.3. Principal reproduction materials included the phenotype-alignment workflow, prespecified downstream results, structural-metric summaries, primary and supplementary energy results, temporal blocks, and residue-candidate tables. Relaxed-threshold signatures were used for sensitivity analyses.

B.4. Reproduction requires verification of system-specific parameterization and equilibration logs, GAFF2/AM1-BCC implementation versions, docking preparation and search parameters, external-cohort models, homology mappings, and chemical-record sources. Main-analysis R/edgeR and AutoDock Vina versions are reported in the Methods. Actual system-specific parameters and missing-information flags are retained in the archive.

### B.5 Computational-toxicology profiles and cross-platform validation of candidate compounds: descriptive analysis

The independent ADMETlab 2.0 platform was used to check concordance for 11 mappable directional endpoints across 16 candidate compounds (16×11=176 endpoint–compound pairs). Concordant and discordant results were both retained to provide early computational-toxicology profiles (Supplementary Figure S3).

Endpoints concordant between platforms indicated an overall low-concern profile: hepatotoxicity was negative in both platforms for 16/16 compounds (100% concordance), acute oral rat toxicity was classified as low for 16/16, human intestinal absorption concordance was 81% (13/16), hERG concordance was 69% (11/16), and CYP2C19 concordance was 75% (Supplementary Figure S3B). Internal-specific endpoints (synoviocyte cytotoxicity, chondrocyte cytotoxicity, and macrophage viability) were classified as low risk for all six compounds entering MD (Supplementary Figure S3A).

Some discordant directions have literature precedents. Four anthraquinones (emodin, rhein, aloe-emodin, and chrysophanol) were classified as Ames-positive by both platforms (purple boxes in Supplementary Figure S3A). CYP1A2-inhibition discrepancies for five flavonoids were associated with the +++ rating in ADMETlab 2.0. Neither observation was used to argue safety. Berberine hERG predictions differed between platforms (internal probability 0.73 classified as High, whereas ADMETlab 2.0 was negative; blue box in Supplementary Figure S3A), requiring further patch-clamp evaluation; this compound did not enter the cellular-validation stage of the present study.

Table B1. Target-resolved entropy-free MM/GBSA results (numerical summary corresponding to Supplementary Figure S7).

| Target | Compound | Independent trajectories, n | Mean ± sample SD (kcal/mol) | Analysis |
| --- | --- | --- | --- | --- |
| IKKβ | Baicalein | 3 | −32.82±3.51 | Primary |
| IKKβ | Wogonin | 3 | −31.18±2.59 | Primary |
| IKKβ | Berberine | 3 | −30.57±2.47 | Primary |
| IKKβ | Oroxylin A | 3 | −33.48±3.96 | Primary |
| IKKβ | Apigenin | 3 | −30.41±2.80 | Primary |
| IKKβ | Coptisine | 3 | −27.33±2.61 | Supplementary |
| IKKβ | Emodin | 3 | −24.77±3.86 | Supplementary; no decomposition |
| NLRP3 | Baicalein | 3 | −27.61±2.47 | Primary |
| NLRP3 | Berberine | 3 | −27.64±2.87 | Primary |
| TLR4–MD2 | Baicalein | 3 | −27.02±3.53 | Primary |
| TLR4–MD2 | Oroxylin A | 3 | −27.03±2.52 | Primary |
| TLR4–MD2 | Wogonin | 3 | −27.82±1.25 | Primary |

Errors are sample SDs across three trajectory estimates, and different targets are interpreted separately. Emodin and coptisine are listed separately as supplementary analyses; emodin was not included in residue decomposition. Triplicate estimates were available for all three TLR4–MD2 compounds and for IKKβ oroxylin A and apigenin. Figure 1C and Supplementary Figure S7 display the same energy dataset.

Table B2. Nine-group supernatant concentrations of three cytokines (mean±SD, n=5; group-level values corresponding to main Figures 5G–I).

| Group | IL-1β (pg/mL) | IL-6 (pg/mL) | TNF-α (pg/mL) |
| --- | --- | --- | --- |
| Control | 7.28±0.29 | 14.32±0.45 | 139.97±3.88 |
| IKK-16 | 7.30±0.29 | 14.36±0.43 | 140.75±3.85 |
| HKSA | 12.08±0.50 | 20.80±0.71 | 224.92±6.52 |
| HKSA+IKK-16 | 8.61±0.23 | 16.52±0.37 | 163.07±3.60 |
| HKSA+BAI(6) | 10.74±0.31 | 19.33±0.43 | 205.14±4.25 |
| HKSA+BAI(12) | 9.70±0.29 | 18.20±0.41 | 189.89±4.03 |
| HKSA+BAI(24) | 8.92±0.24 | 17.31±0.37 | 170.99±3.79 |
| HKSA+BAI(48) | 8.21±0.24 | 15.72±0.38 | 152.20±3.54 |
| HKSA+BAI(24)+IKK-16 | 8.60±0.24 | 16.51±0.38 | 163.11±3.68 |

## Appendix C. Candidate-residue correspondence with canonical sequences

Table C1. Verified correspondences for 35 system–residue candidates.

Table C1 summarizes correspondences between candidate residues and canonical sequences. For each system, replicates 1–3 were linked to UniProt/SIFTS sequence-mapping records by chain, residue name, input number, and insertion code. All candidate chains were A and all insertion codes were blank. Correspondences were consistent across triplicates, and residue amino acids matched the canonical sequence.

| System | Energy label | UniProt canonical site | Replicate verification |
| --- | --- | --- | --- |
| IKKβ—Baicalein | R:A:ILE:165 | O14920 I165 | 3/3 concordant |
| IKKβ—Baicalein | R:A:VAL:29 | O14920 V29 | 3/3 concordant |
| IKKβ—Baicalein | R:A:LEU:21 | O14920 L21 | 3/3 concordant |
| IKKβ—Baicalein | R:A:VAL:152 | O14920 V152 | 3/3 concordant |
| IKKβ—Baicalein | R:A:MET:96 | O14920 M96 | 3/3 concordant |
| IKKβ—Wogonin | R:A:ILE:165 | O14920 I165 | 3/3 concordant |
| IKKβ—Wogonin | R:A:LEU:21 | O14920 L21 | 3/3 concordant |
| IKKβ—Wogonin | R:A:VAL:29 | O14920 V29 | 3/3 concordant |
| IKKβ—Wogonin | R:A:VAL:152 | O14920 V152 | 3/3 concordant |
| IKKβ—Wogonin | R:A:TYR:98 | O14920 Y98 | 3/3 concordant |
| IKKβ—Wogonin | R:A:MET:96 | O14920 M96 | 3/3 concordant |
| IKKβ—Wogonin | R:A:CYS:99 | O14920 C99 | 3/3 concordant |
| IKKβ—Berberine | R:A:ILE:165 | O14920 I165 | 3/3 concordant |
| IKKβ—Berberine | R:A:LEU:21 | O14920 L21 | 3/3 concordant |
| IKKβ—Berberine | R:A:VAL:29 | O14920 V29 | 3/3 concordant |
| IKKβ—Berberine | R:A:MET:96 | O14920 M96 | 3/3 concordant |
| IKKβ—Berberine | R:A:VAL:152 | O14920 V152 | 3/3 concordant |
| IKKβ—Berberine | R:A:TYR:98 | O14920 Y98 | 3/3 concordant |
| NLRP3—Baicalein | R:A:MET:661 | Q96P20 M661 | 3/3 concordant |
| NLRP3—Baicalein | R:A:THR:439 | Q96P20 T439 | 3/3 concordant |
| NLRP3—Baicalein | R:A:VAL:414 | Q96P20 V414 | 3/3 concordant |
| NLRP3—Baicalein | R:A:MET:408 | Q96P20 M408 | 3/3 concordant |
| NLRP3—Baicalein | R:A:THR:407 | Q96P20 T407 | 3/3 concordant |
| IKKβ—Oroxylin A | R:A:TYR:98 | O14920 Y98 | 3/3 concordant |
| IKKβ—Oroxylin A | R:A:ILE:165 | O14920 I165 | 3/3 concordant |
| IKKβ—Oroxylin A | R:A:LEU:21 | O14920 L21 | 3/3 concordant |
| IKKβ—Oroxylin A | R:A:VAL:152 | O14920 V152 | 3/3 concordant |
| IKKβ—Oroxylin A | R:A:MET:96 | O14920 M96 | 3/3 concordant |
| IKKβ—Oroxylin A | R:A:VAL:29 | O14920 V29 | 3/3 concordant |
| IKKβ—Apigenin | R:A:ILE:165 | O14920 I165 | 3/3 concordant |
| IKKβ—Apigenin | R:A:LEU:21 | O14920 L21 | 3/3 concordant |
| IKKβ—Apigenin | R:A:VAL:29 | O14920 V29 | 3/3 concordant |
| IKKβ—Apigenin | R:A:VAL:152 | O14920 V152 | 3/3 concordant |
| IKKβ—Apigenin | R:A:MET:96 | O14920 M96 | 3/3 concordant |
| IKKβ—Apigenin | R:A:ASP:166 | O14920 D166 | 3/3 concordant |

The 35 rows represent system–residue combinations, corresponding to eight distinct canonical residues in IKKβ and five in NLRP3. The triplicate decomposition intersection for NLRP3–berberine covered only two residues, and no candidate met all screening criteria. All candidates use common canonical-residue coordinates to facilitate comparison across ligands and replicates.

## Appendix D. Figure legends

English legends for main Figures 1–7, Supplementary Figures S1–S13, and Appendix Figures A1-1–A1-3 and F1 are provided with the corresponding figures in the main manuscript and this Supplementary Information file.

## Appendix E. Exploratory analyses of external metabolic–inflammatory cohorts: supplementary results

This appendix summarizes analytical methods, quality control, and module-score results for six external metabolic and infection cohorts.

### E.1 Public-cohort analysis of six metabolic–inflammatory modules

For GSE7103, GPL96 probes were mapped to primary gene symbols, multiple probes for the same gene were collapsed by median, and values were log2(x+1)-transformed before comparing infectious and wear samples, producing 13,100 gene–contrast records. Mean gene-effect directions for all six modules were negative in this small external cohort. These directions describe expression differences for infectious relative to wear samples in this cohort only; they cannot be interpreted as obligatory pathway suppression in PJI or pooled directly with labels from the primary patient cohort.

For GSE13670, GPL570 probes were processed using the same principles. Donor-paired S. aureus-versus-control comparisons were performed at 8, 24, and 48 h, producing 65,259 gene–time-point contrast records. NF-κB inflammation and inflammasome/antimicrobial modules had positive mean effects at all three time points; lipid uptake/lipid-droplet and fatty-acid oxidation modules were negative; and cholesterol efflux was positive throughout. Fatty-acid synthesis was near zero and positive at 8 h but negative at 24 and 48 h, indicating time dependence and precluding compression into a single static S. aureus signature.

For GSE189849, raw counts were converted to log2(CPM+0.5) by library size, and module scores for three ATM subpopulations were summarized using three subjects as paired units. For GSE156906, author-provided moderated log2CPM values were used directly for module summaries without rerunning edgeR or DESeq2. GSE235469 contained only three public summary samples. GSE235929 and GSE176171 underwent input-level or donor-level analyses but were not incorporated into the final primary-signature pooling because of sample-size, object-of-comparison, and statistical-level constraints.

In time-stratified quality control for GSE13670, NF-κB inflammation, inflammasome/antimicrobial activity, cholesterol efflux, fatty-acid oxidation, and lipid uptake/lipid-droplet modules retained their directions at 8, 24, and 48 h. Fatty-acid synthesis was near zero and positive at 8 h before turning negative, supporting retention of the time factor rather than use of a time-independent summary effect. GSE235929 underwent only host-surface boundary-description quality control: all six modules covered prespecified genes, but module effects in the 3-versus-3 mutant–wild-type comparison were small and not multiplicity-corrected. This table cannot replace complete dual RNA-seq object separation and was therefore not incorporated into the primary signature.

These analyses were performed in Python using Welch or donor-paired tests and within-contrast BH correction, providing exploratory references for external-direction quality control and subsequent experimental design.

### E.2 Donor-level pseudobulk analysis of human adipose tissue in GSE176171

To supplement the reference for obesity-related adipose-tissue cell states, donor-level pseudobulk analysis was completed for the public human 10X dataset GSE176171. Metadata comprised 363,870 cells, including 137,684 human cells from 13 donors; the expression matrix contained 29,093 features × 137,684 cells. A total of 273 pseudobulk groups were constructed by donor, cell type, and adipose depot, with donors rather than cells as statistical units. Six prespecified modules retained their original gene lists without outcome-driven membership changes.

In the omental depot, where obese (BMI 40–50) and lean (BMI 20–30) comparisons could currently be formed, the macrophage subset included five obese and three lean donors. The fatty-acid synthesis module was lower in obese than lean donors (effect −0.361; Welch P=0.094), and cholesterol efflux had an effect of −0.451 (P=0.318). Remaining module effects were smaller and nonsignificant. Under the prespecified 0.25 effect threshold, only fatty-acid synthesis and cholesterol efflux were flagged as directionally DOWN. These results were not corrected for multiple testing across cell types or globally and serve as donor-level exploratory references.

GSE176171 suggests that module directions in an obesity-related adipose-tissue context depend on cell type and adipose depot; directions from whole tissue or other cell types should not be directly treated as macrophage effects. This analysis can provide a cell-state reference for future macrophage signatures under genuine metabolic stress, but it cannot establish that obesity causes PJI or that SHXD or baicalein reverses these modules.

### E.3 Dual-reference quantification and host–bacterial object separation in GSE235929

For the original mixed host–bacterial project GSE235929, dual-reference quantification was completed using Salmon 1.10.2, the Gencode v45 human reference, and the S. aureus USA300 reference. Twelve samples were processed, with samples as statistical units. Object-level quality control showed bacterial-read fractions of 99.70%–99.99% in cultured-bacteria samples and 0.43%–1.82% in macrophage samples, demonstrating that host and bacterial objects could be distinguished under the current reference system. These proportions reflect sequencing-object assignment quality control, not infection burden or biological efficacy.

The host mac_WT-versus-mac_brnQ1 comparison yielded 25,417 host-gene records; three bacterial contrasts yielded 2,738, 2,486, and 2,774 gene records. In projection of the six host modules, mean log2FC was +0.342 for NF-κB inflammation and −0.168 for fatty-acid synthesis, with other modules near zero. These results are descriptive projections after object separation; they cannot replace a complete pathway model or be directly interpreted as causal changes in IKKβ or NLRP3.

Dual-reference quantification distinguished host-derived from bacteria-derived reads and resolved object attribution at the input level. The current host comparison is 3 versus 3, bacterial and host objects were assessed under different experimental conditions, and more rigorous batch/covariate modeling and independent-cohort replication remain incomplete; the analysis is therefore descriptive.

## Appendix F. Residue-by-compound contact-frequency heat map

![Figure F1](../02_figures/supplementary/Figure_F1.png)

Figure F1. Per-residue contact-frequency heat map of the IKKβ pocket (6 components × 45 residues; three-replicate mean, 50–100 ns window, 4.5 Å cutoff). Darker shading indicates more stable ligand contact across the latter half of the trajectories; shared hotspot residues include LEU21, GLY22, VAL29, LYS44, CYS99, GLY102, VAL152 and ILE165, consistent with the mutant-panel sites (L21A, V29A, K44M, C99S, Y98F, I165A, D166A); ASP166 contact frequency is component-dependent, corroborating the occupancy results in Section 3.4.

## Appendix G. Supplementary machine-learning analyses

### G.1 Analytical methods

Supplementary machine-learning analyses were performed within the phenotype-aligned GSE255786 single cohort. Preprocessing comprised aggregation by identical GeneId, filtering at CPM>1 in ≥20% of samples, log2-CPM transformation, and z-standardization. Repeated stratified fivefold cross-validation (five folds × three repeats) was used to construct LASSO logistic-regression, linear SVM-RFE, and random-forest models. Feature selection and modeling were performed within training folds, and AUC evaluated classification performance.

### G.2 Internal cross-validation results

Internal cross-validation AUCs were 0.991±0.019 for LASSO, 0.984±0.032 for SVM-RFE, and 0.989±0.022 for random forest. LASSO retained EFNA2, NKX3-1, RPS10P7, and S1PR2 in both full-feature and robust variants. Nineteen features were shared by at least two methods, and no feature was shared by all three. These results describe transcriptome-scale separability between PJI and AF.

### G.3 Interpretation

Results arose from internal cross-validation within one cohort, without external validation, calibration, or decision-curve analysis. They therefore describe transcriptomic separability rather than a clinical diagnostic model. Feature rankings reflect genome-wide discriminative information and complement mechanism-prior pathway analyses.

## Appendix H. Supplementary data tables

This appendix summarizes external-cohort references, supplementary-construct evaluation, public perturbation screening, candidate-compound evidence tiers, and current findings cited in the main text.

### H.1 Descriptive references from external datasets

Downstream analyses incorporated prespecified strict-screening results. The primary human cohort used phenotype-corrected effects, whereas external cohorts retained effect estimates from their respective studies without refitting in this study. GSE276597 compared human revision loosening with primary arthroplasty; GSE252481 compared mouse PJI granulocytes with craniotomy controls; GSE295742 compared mouse biofilm-stimulated G-MDSCs with unstimulated controls; GSE30119 compared human S. aureus-infected whole blood with healthy samples; and GSE6269 compared human S. aureus-associated PBMCs with healthy samples. These comparisons were not pooled as a single tissue or disease effect.

Spearman correlations used all matchable genes with finite effects on both sides, without deleting pairs because external P values were unavailable. P values are asymptotic and unadjusted for five-cohort multiplicity; n denotes paired genes rather than patients. Mouse datasets used heuristic uppercase gene-symbol matching, and analyses were restricted to the available 8,470-gene human–mouse three-way intersection. Corresponding effects are differences in mean log2-transformed counts rather than edgeR estimates. Blood-cohort P values are minimum P values after probe aggregation, not gene-level FDRs.

The Top300 signature was selected only from strict UP genes, sorted by ascending FDR, descending logFC, and ascending canonical gene name. External-direction proportions used successfully matched entries as denominators, with missing entries also reported; unmatched genes were not recorded as downregulated. Source-scale effects for 16 prespecified genes are presented separately without pooled estimates across scales.

Genome-wide effects from the primary cohort were compared with five external datasets (Appendix Table H1; Supplementary Figure S5A). PJI prosthetic-interface effects correlated weakly and positively with human peripheral-blood S. aureus infection samples (GSE30119 and GSE6269; ρ=0.21–0.23), showed almost no correlation with aseptic revision tissue (GSE276597; ρ=0.014) or mouse biofilm-stimulated G-MDSCs (GSE295742; ρ=0.085), and correlated moderately with mouse local PJI granulocytes (GSE252481; ρ=0.331). Cross-projection of the Top300 core proinflammatory genes (Supplementary Figure S5B) indicated that systemic infection shared some downstream cytokine signals, whereas the local PJI interface displayed more prominent chemotactic and osteoimmune features. External cohorts provide directional context across different disease and cellular backgrounds.

Table H1. External-effect correlations and strict Top300 directional coverage.

| Dataset | Genes, n | ρ | Unadjusted P | Positive/matched |
| --- | --- | --- | --- | --- |
| GSE276597 | 11,540 | 0.0140 | 0.1321 | 120/221 |
| GSE252481 | 8,470 | 0.3311 | 8.89×10⁻²¹⁶ | 50/115 |
| GSE295742 | 8,470 | 0.0852 | 4.02×10⁻¹⁵ | 36/115 |
| GSE30119 | 11,924 | 0.2257 | 1.37×10⁻¹³⁷ | 115/253 |
| GSE6269 | 9,212 | 0.2100 | 2.56×10⁻⁹² | 95/168 |

Materials and comparison directions for each cohort are described in Appendix H.1. ρ denotes Spearman correlation. The final column gives the number of positive external effects/successfully matched genes among the strict Top300, not the number of externally significant genes.

### H.2 Five-system cross-evaluation of supplementary constructs

To examine sensitivity of the energy pattern to constructs and computational settings, supplementary triplicate 100 ns simulations were analyzed for five systems. This analysis used GROMACS 2025.4, a repaired 619-residue IKKβ construct, the final 100 frames, and 300 K energy evaluation; the primary analysis used a 655-residue construct, 51 frames over 80–100 ns, and 298.15 K. The two result sets are reported separately for comparison of direction and magnitude (Appendix Table H2).

Triplicate matched-protocol MM/GBSA model estimates for IKKβ–coptisine, a Coptis-derived alkaloid, were −27.33±2.61 kcal/mol. Pocket residence was observed in supplementary-construct trajectories (late-window minimum distance approximately 0.21 nm), indicating sustained contacts in the constructed model. An alternative-construct estimate of −24.43±3.15 kcal/mol had the same direction. Results from different constructs, energy protocols, and sampling windows are reported separately.

In both ACHE reference systems, ligands left the pocket within 100 ns (late-window minimum distances increased to 0.6–4.5 nm and ligand RMSD reached 9–19 nm), and MM/GBSA estimates correspondingly returned to zero (triplicate means approximately 0 kcal/mol), showing trajectory behavior distinct from the IKKβ systems. PTGS2–apigenin retained pocket contacts in the model (−28.90±2.64 kcal/mol; late-window minimum distance approximately 0.20 nm). MD2–stigmasterol yielded −50.47±1.80 kcal/mol and served as an external computational reference.

Table H2. Five-system 100 ns MM/GBSA cross-evaluation of supplementary constructs. ΔG is the triplicate mean±sample SD. Residence is the mean ligand–protein minimum distance over the late window (final 10%); trajectory analysis was not available for MD2–stigmasterol. Supplementary analyses used a 619-residue IKKβ construct, final 100 frames, and 300 K and are presented separately from primary results.

| System | Ligand residence (late-window minimum distance) | ΔG, mean ± SD (kcal/mol) | Interpretation |
| --- | --- | --- | --- |
| IKKβ–Coptisine | Stable (0.21 nm; supplementary construct) | −27.33 ± 2.61 (matched-protocol analysis) | Sustained within-model contact (cross-protocol reference only) |
| ACHE–Coptisine | Dissociated (0.6–4.5 nm) | ≈0 (consistent across triplicates) | Structural reference from a different construct |
| ACHE–Oroxylin A | Dissociation/migration (0.0–2.7 nm) | ≈0 (consistent across triplicates) | Structural reference from a different construct |
| PTGS2–Apigenin | Stable (0.20 nm) | −28.90 ± 2.64 | Within-model PTGS2 contact reference |
| MD2–Stigmasterol | Trajectory analysis not available | −50.47 ± 1.80 | External computational reference for MD2 |

### H.3 Public disease signatures and offline drug-reversal screening

Using the LINCS L1000 platform and Connectivity Map resources (Subramanian et al., 2017), we explored whether existing small-molecule perturbations could potentially reverse the core PJI transcriptomic signature, providing auxiliary bioinformatic clues for generating anti-inflammatory candidate compounds. The disease side used the robust QLF signature (1,223 PJI-up and 261 PJI-down genes). After quality-controlled mapping to Entrez IDs, the mappable subsets actually used for directional overlap were 1,169 upregulated and 259 downregulated genes; count differences caused by ID mapping did not alter the formal disease signature. Analyses used fixed-version offline derived data and did not reproduce the complete online connectivity score.

The public drug side used processed LINCS-derived data from dhimmel/lincs and accompanying perturbation, gene, and small-molecule metadata. This fixed-version offline resource was interpreted separately from current CLUE online queries and the present cellular model. For each public DrugBank perturbation, the following quantities were defined:

This procedure describes directional overlap between significant gene sets and is not a complete CMap connectivity score. Because no independent random null distribution or permutation calibration was available at this stage, P values and FDRs were not calculated, and rankings were not interpreted as efficacy, target occupancy, direct binding, or clinical applicability.

A total of 684 public DrugBank perturbations showed directional overlap with at least one disease-signature gene. The top ten entries in the descriptive ranking are listed in Appendix Table H3.

DB04769, DB07101, and DB07159 occupied the top three positions in the descriptive ranking. Only their public perturbation identifiers are retained; they were not directly converted into standard drug names, indications, or treatment recommendations. Candidate ranking has not excluded apparent reversal caused by broad transcriptional suppression, cytotoxicity, stress responses, immunosuppression, or cell-line differences.

PubChem CIDs, public small-molecule metadata matching, exposure evidence, and structural-evidence tiers for 16 SHXD candidate compounds are provided in Appendix Table H4.

Among the 16 candidates, apigenin and emodin matched the downloaded LINCS small-molecule metadata exactly by PubChem CID, providing descriptive references for public perturbation-signature directions. Baicalein, wogonin, berberine, emodin, oroxylin A, and apigenin had triplicate PBC-corrected MM/GBSA model estimates and were assigned to the triplicate structural-estimate tier. Public reversal rankings and formula-compound evidence are presented separately in Appendix Tables H3 and H4.

Table H3. Descriptive ranking of public perturbation candidates (top ten).

| Rank | Public perturbation identifier | Reverse overlap | Same-direction overlap | Covered disease genes | Net reversal | Reverse fraction |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | DB04769 | 49 | 22 | 71 | 27 | 0.690 |
| 2 | DB07101 | 43 | 25 | 68 | 18 | 0.632 |
| 3 | DB07159 | 25 | 10 | 35 | 15 | 0.714 |
| 4 | DB03496 | 69 | 58 | 127 | 11 | 0.543 |
| 5 | DB01809 | 14 | 6 | 20 | 8 | 0.700 |
| 6 | DB03777 | 47 | 39 | 86 | 8 | 0.547 |
| 7 | DB01204 | 65 | 57 | 122 | 8 | 0.533 |
| 8 | DB08911 | 20 | 13 | 33 | 7 | 0.606 |
| 9 | DB00970 | 53 | 47 | 100 | 6 | 0.530 |
| 10 | DB04604 | 57 | 51 | 108 | 6 | 0.528 |

Table H4. Public metadata and evidence tiers for formula candidate compounds.

| Compound | PubChem CID | LINCS CID metadata | Exposure evidence | Structural evidence | Triplicate MM/GBSA mean (kcal/mol) |
| --- | --- | --- | --- | --- | --- |
| Baicalein | 5281605 | No | Public chemical record (not independently quantified) | Triplicate model-energy estimate | −32.82 |
| Berberine | 2353 | No | Public chemical record (not independently quantified) | Triplicate model-energy estimate | −30.57 |
| Wogonoside | 3084961 | No | Public chemical record (not independently quantified) | No triplicate estimate available | — |
| Wogonin | 5281703 | No | Public chemical record (not independently quantified) | Triplicate model-energy estimate | −31.18 |
| Baicalin | 64982 | No | Public chemical record (not independently quantified) | No triplicate estimate available | — |
| Oroxylin A | 5320315 | No | Public chemical record (not independently quantified) | Triplicate model-energy estimate | −33.48 |
| Apigenin | 5280443 | Yes | Public chemical record (not independently quantified) | Triplicate model-energy estimate | −30.41 |
| Chrysin | 5281607 | No | Public chemical record (not independently quantified) | No triplicate estimate available | — |
| Coptisine | 72322 | No | Public chemical record (not independently quantified) | Triplicate model-energy estimate | −27.33±2.61 |
| Palmatine | 19009 | No | Public chemical record (not independently quantified) | No triplicate estimate available | — |
| Jatrorrhizine | 72323 | No | Public chemical record (not independently quantified) | No triplicate estimate available | — |
| Magnoflorine | 73337 | No | Public chemical record (not independently quantified) | No triplicate estimate available | — |
| Emodin | 3220 | Yes | Public chemical record (not independently quantified) | Triplicate model-energy estimate | −24.77 |
| Rhein | 10168 | No | Public chemical record (not independently quantified) | No triplicate estimate available | — |
| Aloe-emodin | 10207 | No | Public chemical record (not independently quantified) | No triplicate estimate available | — |
| Chrysophanol | 10208 | No | Public chemical record (not independently quantified) | No triplicate estimate available | — |

Table H5. Candidate directions and current study findings.

| Candidate direction | Available data | Finding in this study | Research value |
| --- | --- | --- | --- |
| Baicalein/wogonin/berberine–IKKβ | Triplicate structural and endpoint-energy analyses; redocking benchmark | Sustained IKKβ pocket contacts and candidate contact residues | Provides compound–IKKβ structural models |
| Baicalein/berberine–NLRP3 | NLRP3 model contacts and energies | Exploratory structural clues at the inflammasome node | Extends comparison across intracellular inflammatory nodes |
| Compounds–MD2/TLR4 | MD2 geometric contacts in repaired trajectories | Local contact features at the receptor layer | Provides a receptor-level structural reference |
| SHXD formula | Public chemical records; exploratory MRSA assays | Exploratory pathogen-side formula and host-side monomer readouts | Provides chemical-record leads and separate monomer validation |

## Appendix I. Supplementary figures

![Figure S01](../02_figures/supplementary/Figure_S01.png)

Supplementary Figure S1. Public UPLC-HRMS records of the SHXD formula and drug-containing plasma. (A) Formula constituent retention-time vs experimental m/z map colored by chemical class; (B) formula MS mass-error QC (dashed: ±20 ppm); (C) formula chemical-class composition; (D) plasma constituent map with annotated regions for Coptis-related alkaloids, Scutellaria-related flavonoids and anthraquinone-related metabolites; (E) plasma MS mass-error QC; (F) prototype/metabolite composition and major plasma families. All records were curated from a public report; no new spectra were acquired.

![Figure S02](../02_figures/supplementary/Figure_S02.png)

Supplementary Figure S2. Consistency QC of the public UPLC-HRMS records. (A) Pass rates at the |mass error| ≤ 20 ppm bound for the formula (58 records) and plasma (98 records); (B) retention-time distributions; (C) reported MS/MS fragment-count distributions. Pass rates are record-consistency recalculations, not identification accuracy.

![Figure S03](../02_figures/supplementary/Figure_S03.png)

Supplementary Figure S3. Computational toxicology profile and cross-platform concordance (descriptive). (A) Rule-based internal risk probabilities (0–1) for 16 candidate compounds across 16 endpoints; vertical lines separate the three herbs; purple boxes mark four anthraquinones flagged Ames-positive by both platforms, and the blue box with an asterisk marks the berberine hERG discrepancy. (B) Direction concordance with ADMETlab 2.0 for eleven mappable directional endpoints (green ≥70%, orange 40–69%, red <40%; dashed line at 70%). Internal-only and cross-platform results are shown for early safety profiling.

![Figure S04](../02_figures/supplementary/Figure_S04.png)

Supplementary Figure S4. Integrated public evidence for PJI candidate targets (descriptive). (A) Validation-priority ranking of PJI biomarkers across public transcriptomic and proteomic contrasts; (B) integrated evidence matrix (rows sorted by priority; color = normalized evidence score); (C) public datasets and analytical coverage of this study. Based on existing public contrasts; not a substitute for the label-corrected re-analysis (Section 3.2).

![Figure S05](../02_figures/supplementary/Figure_S05.png)

Supplementary Figure S5. External context comparisons from prespecified downstream analysis. (A) Spearman correlations between corrected human PJI effects and all finite matched external effects; n denotes paired genes, not patients. No confidence intervals were available or invented. GSE276597 compares human revision loosening with primary arthroplasty; GSE252481 compares mouse PJI granulocytes with craniotomy controls; GSE295742 compares mouse biofilm-stimulated with unstimulated G-MDSCs; GSE30119 compares human S. aureus infection with healthy whole blood; GSE6269 compares human S. aureus-associated with healthy PBMC samples. (B) Source-scale effect estimates for 16 prespecified genes alongside corrected PJI. Mouse matching uses heuristic uppercase symbols, not validated one-to-one orthology, and is limited to the available 8,470-gene intersection. Mouse values are differences in mean log2-transformed counts from the source analysis, not newly fitted edgeR log2FC. Other external effects retain their original methods. Missing S100A8 in GSE276597 is NA. Effects are descriptive and not pooled; no external significance is inferred from this heatmap. Panel B renders np.sign(matrix) with fixed three-level colors: Decrease, No change and Increase; the colorbar label is Direction (source contrast); NA is gray. Effect magnitudes are not directly comparable across columns because the human corrected PJI effects, human external effects and mouse log2-count mean differences arise from different models and scales. Numeric labels retain source-scale values; color encodes direction only and cross-column color intensity must not be interpreted.

![Figure S06](../02_figures/supplementary/Figure_S06.png)

Supplementary Figure S6. Follow-up diagnostics. (A) Saved per-trajectory MM/GBSA means in three consecutive 17-frame blocks: 80.0–86.4, 86.8–93.2 and 93.6–100.0 ns. All panels use a common energy scale; 3/30 trajectories have absolute last-minus-first block drift ≥5 kcal/mol. The 5 kcal/mol cutoff is a post hoc descriptive flag, not a prespecified significance or convergence criterion. Blocks are not independent replicates and these diagnostics do not prove convergence. (B) Candidate counts are 5, 7, 6, 6 and 6 for IKKβ Baicalein, Wogonin, Berberine, Oroxylin A and Apigenin, and 5 and 0 for NLRP3 Baicalein and Berberine. The total of 35 counts system–residue combinations, not 35 unique binding sites. Candidates are the saved post hoc exploratory screen: evaluable three-replicate coverage, negative contributions in 3/3 trajectories and 9/9 blocks, mean contribution ≤-1 kcal/mol, contact occupancy ≥0.5 in each trajectory, and passed identity checks. Contacts use 50–100 ns, unlike the 80–100 ns energy window; missing decomposition is not zero. The same screen is applied to IKKβ Oroxylin A and Apigenin using triplicate trajectories; identity checks for these two systems use standard-sequence mapping (UniProt O14920 with SIFTS) on all three replicates. IKKβ–Apigenin TYR98 meets the energy gates but its replicate-3 contact occupancy is 0.4905, just below the prespecified 0.5 cutoff, so it is not counted. These thresholds lack independent validation. Decomposition for the three TLR4–MD2 systems is generated but screened only descriptively, not counted as candidates. NLRP3–Berberine has only two residues in the three-replicate decomposition intersection, so zero candidates is not evidence of no binding. Emodin lacks decomposition and is excluded.

![Figure S07](../02_figures/supplementary/Figure_S07.png)

Supplementary Figure S7. Target-resolved MM/GBSA model-energy estimates (|ΔG|, mean ± sample SD across n = 3 replicate trajectories; IKK-16 is shown as a single-trajectory structural reference).

![Figure S08](../02_figures/supplementary/Figure_S08.png)

Supplementary Figure S8. Free-energy landscapes and binding-mode summary of six IKKβ-associated components (three replicate trajectories pooled, descriptive). Each row shows one component (baicalein, wogonin, berberine, oroxylin A, apigenin and emodin) in four panels: two-dimensional free-energy landscape, three-dimensional free-energy surface, representative complex conformation and per-residue interaction sketch. The full system–residue contact-frequency matrix is shown in Appendix Figure F1; model-energy summaries follow Supplementary Figure S7.

![Figure S09](../02_figures/supplementary/Figure_S09.png)

Supplementary Figure S9. Coverage and structural descriptors. (A) Forty-five active trajectories in 15 systems, with three trajectories per system. Open squares indicate trajectories ending before 100 ns. (B,C) Each point is a saved nominal 50–100 ns trajectory mean; diamonds and whiskers show the across-trajectory arithmetic mean and sample SD (n=3). Protein BB denotes protein backbone self-RMSD. Repaired TLR4–MD2 ligand RMSD uses heavy atoms after protein-backbone fitting and is shown with squares; apo entries are NA.

![Figure S10](../02_figures/supplementary/Figure_S10.png)

Supplementary Figure S10. Multidimensional computational profile of five IKKβ ligands (descriptive). Six independently normalized axes (outer = stronger): |MM/GBSA|, pocket stabilization (−ΔRMSF), ligand trajectory stability (1−RMSD/max), D166 contact occupancy, I165 anchoring dependence (ΔΔG) and |Vina|. Axes do not compose a ranking; the RMSD axis mixes two definitions (see Sections 2.4 and 3.3).

![Figure S11](../02_figures/supplementary/Figure_S11.png)

Supplementary Figure S11. Gene-level differential expression in prespecified inflammatory modules. (A) TLR2/TLR4/MyD88 module; (B) canonical NF-κB module. Orange diamonds meet both BH FDR < 0.05 and |log2FC| > 1, blue squares meet the FDR threshold only, and open gray circles have FDR ≥ 0.05. IL1B belongs to both modules.

![Figure S12](../02_figures/supplementary/Figure_S12.png)

Supplementary Figure S12. Candidate compound–target hypothesis network and descriptive centrality. (A) Complete hypothesis network for 16 candidate compounds; (B) normalized compound centrality; (C) composite target-centrality ranking based on normalized degree, weighted degree, betweenness and PageRank. Networks integrate public annotations and literature relations for candidate nomination and experimental prioritization.

![Figure S13](../02_figures/supplementary/Figure_S13.png)

Supplementary Figure S13. Redocking benchmark for co-crystal ligands. Bars show heavy-atom RMSD of the rank-1 redocked pose, and the dashed line marks the 2.0 Å reference criterion. This QC evaluates pose reproduction by static docking and informs the subsequent explicit-solvent MD analysis.
