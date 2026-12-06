# Input Data Dictionary

Input tables are not included in this repository. They must be supplied locally by an authorized user. All input files are UTF-8, tab-delimited text files.

## `asv_relative_abundance.tsv`

- First column: ASV identifier (header may be `OTU`); rows represent ASVs.
- Remaining columns: sample identifiers matching the `SampleID` column in `sample_metadata.tsv`.
- Values: normalized relative abundances. The workflows do not convert values to raw counts or apply additional normalization or rarefaction.
- Used by both analysis scripts.

## `sample_metadata.tsv`

- `SampleID`: unique sample identifier matching a column in `asv_relative_abundance.tsv`.
- `Group`: group assignment (the study groups are NUA, YP, YC, XP, and XC).
- Used by both analysis scripts.

## `taxonomy.tsv`

- First column: ASV identifier matching the first column of `asv_relative_abundance.tsv` (header may be `id`).
- Remaining columns: taxonomic assignments, from Kingdom through genus where available.
- Used by the network analysis script to annotate nodes.

The input paths can be provided through the `ASV_TABLE`, `SAMPLE_METADATA`, and `TAXONOMY_TABLE` environment variables. If these variables are unset, the scripts look for the corresponding filenames in a local `data/` directory, which is excluded from version control.