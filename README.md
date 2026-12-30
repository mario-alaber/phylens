# PhyLens

![Nextflow](https://img.shields.io/badge/Nextflow-DSL2-24B064?logo=nextflow&logoColor=white)
![R](https://img.shields.io/badge/R-Package-276DC3?logo=r&logoColor=white)
![Data source](https://img.shields.io/badge/Data%20source-Open%20Tree%20of%20Life-596579)
![Release](https://img.shields.io/github/v/tag/mario-alaber/phylens?label=Release&color=305A91)

A modular Nextflow pipeline for systematic phylogenetic sampling, contextual tree retrieval and tree quality assessment using the [Open Tree of Life](https://tree.opentreeoflife.org/).

PhyLens identifies taxonomic groups at a specified rank within a root taxon, retrieves their corresponding subtrees from the synthetic tree, and optionally selects a larger ancestral subtree for each group. Taxonomic representation and topological resolution are quantified to support the selection of trees for downstream comparative analyses.

The scientific functions are implemented in a standalone [R package](package/), while Nextflow handles task scheduling, parallel execution, environment management and result aggregation. No manual installation of the package is required to run the pipeline.

## Workflow

![PhyLens workflow](docs/workflow.svg)

All processing modules use the R library prepared by `INSTALL`. `REPORT` records run provenance independently of the processing tasks.

| Module | Description |
| --- | --- |
| `INSTALL` | Install the R package bundled with the selected pipeline revision into a task-specific library. |
| `RANKS` | Enumerate taxa at the requested rank within the selected root taxon. |
| `FOCAL` | Retrieve synthetic subtrees and apply focal tip-count limits. |
| `GLOBAL` | Select the smallest ancestral subtree satisfying the external ratio and size constraints. |
| `METADATA` | Calculate tip counts, taxonomic coverage, taxonomic purity and topological resolution. |
| `SCORE` | Calculate focal and combined tree quality scores. |
| `VISUALIZE` | Highlight focal branches within the global tree and export an SVG. |
| `REPORT` | Record input identity, execution settings and Open Tree of Life version information. |

A **focal tree** is the synthetic subtree returned for a target taxon; it may include taxa outside the requested taxonomic group. A **global tree** provides its broader phylogenetic context. Global retrieval and visualization can be disabled. Visualization requires an eligible global tree.

## Requirements

- [Nextflow](https://www.nextflow.io/) >= 25.10 (workflow output syntax; 26.04.6 was used for earlier PhyLens development).
- A Java runtime compatible with the selected Nextflow release.
- [Conda](https://docs.conda.io/) or a compatible Nextflow-supported environment manager.
- Internet access for retrieving the pipeline, resolving software dependencies and querying the Open Tree of Life API.
- A local Open Tree Taxonomy (OTT) `taxonomy.tsv` file.

Conda integration is enabled in [`nextflow.config`](nextflow.config). The runtime environment is defined in [`env.yml`](env.yml), including `ape` and `rotl`. Nextflow installs the bundled R package into a separate library within its work directory and makes that library available to downstream tasks.

## Data

Download a release of [Open Tree Taxonomy](https://tree.opentreeoflife.org/about/taxonomy-version/ott3.7). The following example uses OTT 3.7, the download series used for the archived example (whose local `version.txt` reports `3.7draft1`).

Run these commands from a directory in which you want to keep your data and results:

```bash
mkdir -p data
wget -O data/ott3.7.tgz https://files.opentreeoflife.org/ott/ott3.7/ott3.7.tgz
tar -xzf data/ott3.7.tgz -C data
```

The examples below assume the extracted taxonomy is at `data/ott3.7/taxonomy.tsv`. Keep the original `version.txt` in the same directory as `taxonomy.tsv` to allow the execution report to identify the local OTT release. The archive is not bundled with PhyLens.

The local OTT file is used for taxonomic enumeration. Tree retrieval and the reference terminal taxa used for quality assessment are obtained from the online API.

## Installation and updates

Download or update the cached workflow directly from GitHub:

```bash
nextflow pull mario-alaber/phylens -r main
```

To retrieve a published revision, replace `main` with its release tag. The workflow can also be downloaded automatically on the first `nextflow run` invocation. No manual cloning is required.

## Usage

### Run from GitHub

PhyLens can be launched directly from GitHub, without cloning the repository or manually installing the R package. Nextflow retrieves and caches the workflow code and prepares its dependencies automatically.

```bash
nextflow run mario-alaber/phylens -r main -latest \
    --input "$PWD/data/ott3.7/taxonomy.tsv" \
    --taxon Galliformes \
    --rank family
```

This retrieves eligible family-level focal and global trees and calculates the corresponding quality metrics and scores.

### Focal trees only

```bash
nextflow run mario-alaber/phylens -r main -latest \
    --input "$PWD/data/ott3.7/taxonomy.tsv" \
    --taxon Chordata \
    --rank order \
    --run_global false
```

### Focal and global trees with visualization

```bash
nextflow run mario-alaber/phylens -r main -latest \
    --input "$PWD/data/ott3.7/taxonomy.tsv" \
    --taxon Galliformes \
    --rank family \
    --run_visualize true \
    --visualize_type fan
```

### Revision selection and resuming

The examples above follow the development branch (`main`); `-latest` refreshes the cached repository. For a reproducible analysis, replace `-r main -latest` with `-r TAG_OR_COMMIT`, using a published release tag or exact commit containing the required functionality. See [Releases](https://github.com/mario-alaber/phylens/releases).

Append `-resume` to reuse eligible cached tasks. Keep the `.nextflow/` cache and the `work/` directory intact. Use `-output-dir /path/to/results` and `-work-dir /path/to/work` to store outputs and temporary files outside the launch directory if required.

## Parameters

Defaults are defined in [`params.config`](params.config). Override them using the corresponding command-line arguments.

| Parameter | Default | Description |
| --- | --- | --- |
| `--input` | `data/taxonomy.tsv` (relative to the launch directory) | Path to the local OTT taxonomy file. |
| `--taxon` | `Animalia` | Root taxon for systematic sampling. |
| `--rank` | `family` | Taxonomic rank (e.g. `order`, `family`, `genus`). |
| `--min_focal_size` | `100` | Minimum focal tree tip count. |
| `--max_focal_size` | `10000` | Maximum focal tree tip count. |
| `--run_global` | `true` | Retrieve global trees and calculate combined scores. |
| `--min_external_ratio` | `0.25` | Minimum number of additional global tips relative to the focal tip count. |
| `--max_global_size` | `25000` | Maximum global tree tip count; cannot exceed 25000. |
| `--minkowski_p` | `4` | Minkowski exponent ($p \ge 1$). |
| `--run_visualize` | `false` | Export a visualization for each available focal–global pair. |
| `--visualize_type` | `fan` | Plot style: `fan`, `phylogram` or `cladogram`. |

The external ratio is defined as

$$
r_{\mathrm{ext}} = \frac{n_{\mathrm{global}} - n_{\mathrm{focal}}}{n_{\mathrm{focal}}},
$$

where $n$ denotes the number of tips in the corresponding tree. The default threshold of 0.25 requires at least 25% additional tips in the global tree relative to the focal tree.

## Quality assessment

For a tree with tip set $T$ and reference terminal OTT identifier set $A$, PhyLens evaluates the following metrics:

| Metric | Definition | Interpretation |
| --- | --- | --- |
| Taxonomic coverage | $\lvert T \cap A\rvert / \lvert A\rvert$ | Fraction of reference terminal taxa recovered in the tree. |
| Taxonomic purity | $\lvert T \cap A\rvert / n_{\mathrm{tips}}$ | Fraction of tree tips represented by reference terminal taxa. |
| Resolution ratio | $(b-1)/(n_{\mathrm{tips}}-2)$ | Proportion of branching internal nodes relative to a fully bifurcating rooted tree. |

Here, $b$ counts internal nodes with at least two children. Resolution is undefined for trees with two or fewer tips. When no reference OTT identifier is available, coverage and purity are recorded as `NA`; this may occur for global nodes identified only by a synthetic node ID.

Quality scores are calculated as one minus the normalized Minkowski distance from an ideal vector of ones:

$$
Q = 1 - \left(\frac{1}{n}\sum_{i=1}^{n}(1-x_i)^p\right)^{1/p},
$$

where $x_i$ represents a quality metric, $n$ is the number of included metrics and $p$ is the configured exponent. All included metrics have equal weight.

| Score | Included metrics |
| --- | --- |
| `focal_score` | Focal coverage, focal purity and focal resolution. |
| `combined_score` | The three focal metrics and global resolution. |

Scores range from 0 to 1, with higher values indicating better agreement with the ideal metric values. Increasing $p$ gives greater influence to low-scoring metrics. A missing required metric yields `NA` for the corresponding score. If a global tree is not available, the focal score can still be calculated and the combined score is `NA`.

These scores support tree screening and are not estimates of branch support, phylogenetic accuracy or statistical confidence. No universal quality threshold is imposed by the pipeline.

## Configuration

| File or directory | Purpose |
| --- | --- |
| [`main.nf`](main.nf) | Workflow orchestration and output publishing. |
| [`nextflow.config`](nextflow.config) | Runtime settings, resource allocation, concurrency and output configuration. |
| [`params.config`](params.config) | Default sampling, filtering, scoring and visualization parameters. |
| [`env.yml`](env.yml) | Conda environment for the processing modules. |
| [`modules/`](modules/) | Nextflow process definitions and reporting functions. |
| [`package/`](package/) | R package source, documentation and tests. |

Custom Nextflow configuration can be supplied using `-c /path/to/custom.config`, for example to select an HPC executor or adjust CPU, memory and concurrency limits. API-dependent tasks should be parallelized conservatively.

## Output structure

Results are published under `results/<taxon>/` by default. The repository includes a complete [Galliformes example](examples/Galliformes/) generated with global retrieval and visualization enabled:

```text
results/Galliformes/
├── ranks.tsv
├── report.tsv
├── scores.tsv
├── summary.tsv
├── Megapodiidae/
│   ├── Megapodiidae.focal.nwk
│   ├── Megapodiidae.focal.metadata.tsv
│   ├── Megapodiidae.global.nwk
│   ├── Megapodiidae.global.metadata.tsv
│   └── Megapodiidae.svg
└── Phasianidae/
    ├── Phasianidae.focal.nwk
    ├── Phasianidae.focal.metadata.tsv
    ├── Phasianidae.global.nwk
    ├── Phasianidae.global.metadata.tsv
    └── Phasianidae.svg
```

| Output | Description |
| --- | --- |
| [`ranks.tsv`](examples/Galliformes/ranks.tsv) | Candidate taxonomic groups and OTT identifiers. |
| `*.focal.nwk` | Retained focal trees in Newick format. |
| `*.global.nwk` | Eligible ancestral trees in Newick format. |
| `*.metadata.tsv` | Individual tree metadata and quality metrics. |
| [`summary.tsv`](examples/Galliformes/summary.tsv) | Aggregated tree metadata, one row per retained tree. |
| [`scores.tsv`](examples/Galliformes/scores.tsv) | Focal and combined quality scores, ordered by descending focal score. |
| `*.svg` | Optional vector graphic highlighting the focal tree within its global context. |
| [`report.tsv`](examples/Galliformes/report.tsv) | Execution provenance and Open Tree of Life version checks. |

## Standalone R package

The same scientific functions are available directly in R. To install from GitHub, use `remotes` in an R environment with access to the package dependencies:

```r
# Install remotes first if necessary:
# install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_github("mario-alaber/phylens", ref = "main", subdir = "package")
library(phylens)
```

For a version-specific installation, set `ref` to the required release tag or commit. To sample and assess a single group:

```r
groups <- ranks("data/ott3.7/taxonomy.tsv", "Galliformes", "family")

if (nrow(groups) > 0) {
    f <- focal(groups$ott_id[1])
    if (!is.null(f)) {
        g <- global(f)
        fm <- metadata(f)
        gm <- if (is.null(g)) NULL else metadata(g)
        score(fm, gm)
        if (!is.null(g)) visualize(f, g, type = "fan")
    }
}
```

The package operates on individual groups and `phylo` objects; Nextflow is responsible for parallel execution in the pipeline. Function documentation is available through `help(package = "phylens")`.

## Reproducibility and limitations

The execution report stores the pipeline revision and commit when available, the Nextflow version, run parameters, execution status, the local taxonomy version label and SHA-256 checksum, and remote taxonomy and synthetic tree identifiers at the beginning and end of the run.

A fixed pipeline revision and local OTT release do not freeze the online synthetic tree or taxonomy API. The remote version check identifies observed changes, but cannot prove that resources were constant throughout the run. Cached results recovered with `-resume` may come from an earlier API release. For a fresh observation, run without `-resume` and archive the retrieved trees, report and exact software environment together.

The Conda dependencies are not locked to exact builds. Record the resolved R and package versions for formal reproducibility. Retrieved trees can contain polytomies and lack calibrated branch lengths. Taxonomic membership and the synthetic topology may disagree, including at the focal root.

## References

When using PhyLens in scientific work, identify the repository revision and OTT release, and cite the underlying data and software as appropriate:

- Hinchliff et al. (2015). Synthesis of phylogeny and taxonomy into a comprehensive tree of life. *PNAS*. [doi:10.1073/pnas.1423041112](https://doi.org/10.1073/pnas.1423041112).
- Michonneau, Brown & Winter (2016). rotl: an R package to interact with the Open Tree of Life data. *Methods in Ecology and Evolution*. [doi:10.1111/2041-210X.12593](https://doi.org/10.1111/2041-210X.12593).
- Di Tommaso et al. (2017). Nextflow enables reproducible computational workflows. *Nature Biotechnology*. [doi:10.1038/nbt.3820](https://doi.org/10.1038/nbt.3820).
- Consult `citation("ape")` in the R environment for the citation corresponding to the installed `ape` package.
