# ReMine-BJI × baicalein — merged working draft v3

**Status: illustrated working draft; not a final submission release.** The source manuscript is explicitly labelled “Antibacterial results pending” and still contains AB1–AB5 and V1–V2 author placeholders. This branch preserves the existing `main` branch and the JEO v09 release.

## Contents

- `manuscript/BJI_Baicalein_v3_working_draft.md`: searchable text extracted without changing the scientific wording; figure links and Markdown tables added.
- `figures/Figure_01.png`–`Figure_07.png`: the seven main figures supplied in the merged package.
- `BJI_Baicalein_v3_public_payload.zip`: downloadable public package containing the searchable manuscript, figures, selected source data, audit report and hashes.
- `data/source_data/` inside the archive: selected processed clinical, host, ELISA and structural data; no raw trajectories.

## Related public code and clinical calls

- ReMine-BJI code and synthetic demonstration data: https://github.com/mbc828/shxd
- Coded 122 sample-level gene calls: https://github.com/mbc828/shxd/blob/main/deidentified_results/sample_level_gene_calls.csv
- Field definitions: https://github.com/mbc828/shxd/blob/main/deidentified_results/README.md
- Existing SHXD–PJI public code snapshots remain under `03_code/public/` in this repository. The merged working package did not contain a separately validated, complete code release; no claim of one-click reproduction is made.

## Public-release boundary

Excluded: `90_Authors_only_DO_NOT_UPLOAD`, patient FASTQ files, the 51-file/case mapping, direct patient identifiers, clinical supplementary documents pending disclosure review, signature/declaration files, uncropped WB images, raw ELISA plate exports, complete MD trajectories, local audit directories and simulated CCK-8 data.

The automated audit checks hidden worksheets, external workbook links, local-path strings and PNG metadata. It is not a substitute for the authors' ethics, consent, data-sharing and final scientific review. Antibacterial and CCK-8 placeholders must be resolved before any final release or submission.
