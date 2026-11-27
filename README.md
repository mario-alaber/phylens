# PhyLens

**Systematic phylogenetic sampling and tree quality assessment using Open Tree of Life.**

PhyLens is a Nextflow pipeline that retrieves phylogenetic trees for taxonomic groups at a user-defined rank, optionally identifies their broader phylogenetic context, and evaluates their suitability for comparative analyses. It uses Open Tree Taxonomy (OTT) as a taxonomic reference and the Open Tree of Life synthetic tree as a source of phylogenetic relationships.

## Workflow

![PhyLens workflow](docs/workflow.svg)

1. **RANKS:** identify taxa of the requested rank within the specified root taxon.
2. **FOCAL:** retrieve each group's subtree and apply the focal tree size constraints.
3. **GLOBAL (optional):** retrieve the smallest eligible ancestral subtree that satisfies the minimum external ratio and maximum global size.
4. **METADATA:** calculate taxonomic coverage, taxonomic purity and topological resolution.
5. **SCORE:** calculate a focal quality score for each sampled group and, when available, a combined score including global resolution.

A **focal tree** represents the taxonomic group of interest. Its **global tree** includes the focal clade and additional related lineages, providing a broader phylogenetic context. By default, both trees are retrieved. With `--run_global false`, GLOBAL is skipped and only focal trees are passed to METADATA and SCORE. The workflow diagram shows the full workflow with GLOBAL enabled. Execution provenance is collected separately by REPORT, a set of auxiliary Nextflow functions rather than an additional process.

## Requirements
- [Nextflow](https://www.nextflow.io/) 26.04.6 (tested version)
- [Conda](https://docs.conda.io/) to manage the R dependencies defined in `env.yml`, including `rotl` and `ape`.
- An internet connection to query the Open Tree of Life API.
- A local copy of the Open Tree Taxonomy file (`taxonomy.tsv`).

## Getting started

Clone the repository:

```bash
git clone https://github.com/mario-alaber/phylens.git
cd phylens
```

Download [OTT 3.7](https://tree.opentreeoflife.org/about/taxonomy-version/ott3.7) from Open Tree of Life, extract the archive and place `taxonomy.tsv` in the `data/` directory. Keep the accompanying `version.txt` beside `taxonomy.tsv` to allow the execution report to record the local OTT release. The taxonomy is not bundled with the repository.

Run the pipeline using the default parameters:

```bash
nextflow run .
```

To sample families within Galliformes instead:

```bash
nextflow run . --taxon Galliformes --rank family
```

You can also supply a taxonomy file stored elsewhere:

```bash
nextflow run . --taxon Chordata --rank family --input /path/to/taxonomy.tsv
```

To retrieve and assess focal trees only, without their broader phylogenetic context:

```bash
nextflow run . --run_global false
```

Nextflow manages the software dependencies through the supplied Conda environment file. To resume a previous execution, append `-resume` to the command, keeping the Nextflow cache and work directory intact.

## Parameters

Default values are defined in `params.config`. They can be edited in that file or overridden using command-line arguments.

| Parameter | Default | Description |
| --- | --- | --- |
| `input` | `data/taxonomy.tsv` (relative to the project directory) | Path to the local OTT taxonomy file. |
| `taxon` | `Animalia` | Root taxon within which groups are sampled. |
| `rank` | `family` | Taxonomic rank to sample (e.g. `family`, `order`, `genus`). |
| `min_focal_size` | `100` | Minimum number of focal tree tips. |
| `max_focal_size` | `10000` | Maximum number of focal tree tips. |
| `run_global` | `true` | Whether to retrieve global trees and calculate the additional combined quality score. |
| `min_external_ratio` | `0.25` | Minimum ratio of external tips to focal tips (only used when `run_global` is enabled). |
| `max_global_size` | `25000` | Maximum number of global tree tips (only used when `run_global` is enabled). |
| `minkowski_p` | `4` | Exponent of the Minkowski-based quality score (p ≥ 1). |

The external ratio is defined as:

$$
\mathrm{external\_ratio} = \frac{n_{\mathrm{global}}-n_{\mathrm{focal}}}{n_{\mathrm{focal}}}
$$

For example, a minimum external ratio of 0.25 requires a global tree to contain at least 25% more tips than the focal tree.

## Phylogenetic quality score

Two scores are calculated using equally weighted metrics: `focal_score` uses the three focal metrics, while `combined_score` additionally includes global resolution when GLOBAL is enabled and a global tree is available.

| Metric | Tree | Interpretation |
| --- | --- | --- |
| Taxonomic coverage | Focal | Proportion of reference terminal taxa represented in the tree. |
| Taxonomic purity | Focal | Proportion of tree tips matching reference terminal taxa. |
| Resolution ratio | Focal | Degree of topological resolution. |
| Resolution ratio | Global | Degree of topological resolution (combined score only). |

The score is based on the normalized, inverted Minkowski distance from an ideal vector of $n$ ones:

$$
Q = 1 - \left(\frac{1}{n}\sum_{i=1}^{n}(1-x_i)^p\right)^{1/p}
$$

Here, $x_i$ denotes a quality metric, $p$ is the configurable exponent, and $n$ is the number of included metrics ($n=3$ for `focal_score` and $n=4$ for `combined_score`). Higher scores indicate better combined metric values; larger exponents penalize low individual metric values more strongly.

Both scores range from 0 to 1. The focal score is independent of `run_global`. Missing required metrics yield `NA` for the affected score. If GLOBAL is disabled or no eligible global tree is found, the combined score is `NA`, but the focal score is still calculated when its metrics are available. The two scores assess different sets of metrics and should not be treated as interchangeable.

`scores.tsv` always contains the columns `id`, `focal_score` and `combined_score`, sorted by descending focal score (missing scores last). Groups with focal metadata are retained even if global metadata is unavailable. If no focal trees are retained, the scores file contains only its header.

The score is a screening criterion, not a measure of statistical support for individual branches or a guarantee of phylogenetic accuracy. Users should choose a quality threshold appropriate to their research question.

## Output

Results are organized under `results/<taxon>/`. The repository includes [an example output for Galliformes](examples/Galliformes/) so that users can inspect the files without running the pipeline. Archived example scores may use the previous single-score format. The following layout illustrates a run with GLOBAL enabled.

```text
results/Galliformes/
├── ranks.tsv
├── report.tsv
├── scores.tsv
├── summary.tsv
├── Megapodiidae/
│   ├── Megapodiidae.focal.nwk
│   ├── Megapodiidae.global.nwk
│   ├── Megapodiidae.focal.metadata.tsv
│   └── Megapodiidae.global.metadata.tsv
└── Phasianidae/
    ├── Phasianidae.focal.nwk
    ├── Phasianidae.global.nwk
    ├── Phasianidae.focal.metadata.tsv
    └── Phasianidae.global.metadata.tsv
```

| Output | Description |
| --- | --- |
| `report.tsv` | Execution parameters, input identity, software version and OpenTree version checks. |
| `ranks.tsv` | Candidate taxonomic groups and their OTT identifiers. |
| `*.focal.nwk` | Focal trees in Newick format. |
| `*.global.nwk` | Global trees in Newick format (only generated when GLOBAL is enabled). |
| `*.metadata.tsv` | Tree-level metadata and quality metrics. |
| `summary.tsv` | Combined tree metadata across groups (focal only when GLOBAL is disabled). |
| `scores.tsv` | Focal and combined quality scores by group; combined scores are `NA` when unavailable. |

With `--run_global false`, no new global trees or global metadata files are generated. Previously published global files are not automatically removed from an existing results directory.

## Execution report

PhyLens automatically collects execution information at startup and writes `report.tsv` to `results/<taxon>/` on workflow completion. REPORT is implemented as auxiliary Nextflow functions in `modules/report.nf`, not as a separate process. No additional software or parameters are required.

The report contains two tab-separated columns, `parameter` and `value`:

| Field | Description |
| --- | --- |
| `phylens_revision`, `phylens_commit` | Pipeline revision and commit reported by Nextflow, when available. |
| `nextflow_version` | Nextflow version used for the execution. |
| `run_name` | Nextflow execution name. |
| `execution_start`, `execution_end` | Execution timestamps. |
| `execution_success` | Whether the workflow completed successfully. |
| `resumed` | Whether execution was requested with `-resume`. |
| `local_ott_version` | Local OTT release label read from `version.txt` beside `taxonomy.tsv`. |
| `local_ott_sha256` | SHA-256 checksum of the local taxonomy file. |
| `opentree_api` | API version used for the report queries (`v3`). |
| `synthetic_tree_start`, `synthetic_tree_end` | Synthetic tree identifiers observed at startup and completion. |
| `synthetic_ott_start`, `synthetic_ott_end` | OTT versions associated with the synthetic tree at startup and completion. |
| `remote_ott_start`, `remote_ott_end` | Versions reported by the remote taxonomy service at startup and completion. |
| `opentree_version_check` | Comparison of the three remote version fields between startup and completion. |
| `param.*` | Pipeline parameter names and values, including `run_global`. |

Unavailable values are recorded as `NA`. In particular, Nextflow may not provide a revision or commit when running a local checkout with `nextflow run .`. Keep the original `version.txt` alongside `taxonomy.tsv` to record the local OTT release; the checksum is calculated even when this label is unavailable. The label itself is not independently verified against the taxonomy file contents.

### Open Tree of Life versions

The API version, synthetic tree release and taxonomy release are independent identifiers. The local taxonomy used by RANKS may also differ from the taxonomy used to construct the remote synthetic tree or from that exposed by the remote taxonomy service.

The version check is `unchanged` when all three remote version fields are available and match at both observations, `changed` when at least one available pair differs, or `unknown` when a value is unavailable and no difference has been detected. A `changed` or `unknown` result triggers a warning.

## Reproducibility and limitations

The execution report provides traceability but does not pin the online synthetic tree to a historical release. Matching version observations at startup and completion do not prove that the remote resources remained unchanged throughout the run. Results may therefore change as Open Tree of Life is updated, even with the same local taxonomy and pipeline parameters.

Version queries are repeated even with `-resume`; cached trees may originate from an earlier release. For a fresh version-specific observation, run without `-resume` and archive the resulting trees together with their report. The report is replaced on subsequent runs in the same output directory.

The report does not currently record uncommitted local code changes or the exact versions of R and its packages. For reproducible analyses, retain the pipeline revision or a copy of the executed code and the software environment alongside the results.

The retrieved trees summarize available phylogenetic and taxonomic information. They may contain polytomies and are not necessarily time-calibrated. The quality score does not establish that every resolved relationship has independent phylogenetic support.

