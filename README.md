# Marine Bacterial Community Analysis

R scripts for inspecting the analysis workflows used for ASV-level diversity, Bray-Curtis ordination, and microbial co-occurrence networks in the associated study.

## Repository contents

- `scripts/network_analysis.R`: ASV filtering, group-specific network construction, topology calculations, hub ranking, robustness and natural-connectivity analyses, cohesion, and node subsampling.
- `scripts/diversity_pcoa_analysis.R`: Chao1, Shannon, and Simpson diversity; Kruskal-Wallis tests with Dunn pairwise comparisons and Benjamini-Hochberg adjustment; Bray-Curtis PCoA and PERMANOVA.
- `DATA_DICTIONARY.md`: required input-table formats and column definitions. The input data themselves are not included.
- `install_dependencies.R`: R package dependency list for the workflows.
- `.gitignore`: excludes local input files and generated results.

## Input data

No study input tables are distributed in this repository. The scripts require locally supplied tables in the formats described in `DATA_DICTIONARY.md`:

- `asv_relative_abundance.tsv`
- `sample_metadata.tsv`
- `taxonomy.tsv` (network analysis only)

Input paths are read from the `ASV_TABLE`, `SAMPLE_METADATA`, and `TAXONOMY_TABLE` environment variables. When an environment variable is unset, its script looks for the expected filename under a local `data/` directory. That directory is excluded from version control to help prevent accidental addition of private input data.

The abundance table must contain ASVs in rows and samples in columns. Sample identifiers must match exactly between the abundance table and metadata. Metadata must contain `SampleID` and `Group` columns. The network workflow also requires taxonomy identifiers matching the ASV IDs.

## Analysis overview

The network workflow retains ASVs with relative abundance greater than 0.2% in at least 10% of all samples. Within each group, Spearman correlations are calculated; edges are retained at `|rho| > 0.75` and unadjusted two-sided correlation-test `P < 0.05`. Network links are exploratory co-occurrence associations and do not establish direct microbial interactions. No multiple-testing correction is applied to network correlations. Network size comparisons use induced subnetworks with a common node count; 20,000 node subsets are evaluated in memory, and their 2.5th and 97.5th percentiles describe node-subset variability rather than confidence intervals.

Alpha-diversity group differences are assessed using Kruskal-Wallis tests followed by Dunn pairwise comparisons with Benjamini-Hochberg adjustment. Bray-Curtis dissimilarities are used for PCoA and PERMANOVA. Numerical summaries are calculated in memory and are not exported as tables. When executed by an authorized user with local inputs, the scripts save PDF figures under `results/`; local inputs and generated results are excluded from version control.

## Dependencies

R 4.1 or later and the packages listed in `install_dependencies.R` are required for execution. The scripts are supplied for source-code inspection and peer review; this repository does not contain the data required to reproduce the study analyses.

## Code permissions

The code is provided solely for inspection and peer review of the associated study. No permission is granted to run, use, reproduce, modify, redistribute, or create derivative works from the code. Any use beyond inspection and review requires prior written permission from the authors. No `LICENSE` file is included.