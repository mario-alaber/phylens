# PhyLens

![R](https://img.shields.io/badge/R-Package-276DC3?logo=r&logoColor=white)
![Data source](https://img.shields.io/badge/Data%20source-Open%20Tree%20of%20Life-596579)
![Release](https://img.shields.io/github/v/tag/mario-alaber/phylens?label=Release&color=305A91)

PhyLens is an R package for systematic phylogenetic sampling, contextual tree retrieval and tree quality assessment using the [Open Tree of Life](https://tree.opentreeoflife.org/). It provides individual, sequential functions that operate on Open Tree Taxonomy (OTT) identifiers, R data frames and `ape::phylo` objects.

## Installation

PhyLens requires R, `ape` and `rotl`. An internet connection is required for installation from GitHub and for queries to the Open Tree of Life API. No manual cloning is necessary.

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_github("mario-alaber/phylens", ref = "v1.3.0")
library(phylens)
```

The example selects the first standalone package release (after publication). To install the development branch, use `ref = "main"`. For earlier combined releases, the R package is in `subdir = "package"` (where present). Install a specific release or commit for reproducible analyses.

If using Conda, the development environment can be created with:

```bash
conda create -n phylens-r -c conda-forge r-base r-ape r-rotl r-remotes r-devtools r-usethis r-roxygen2 r-testthat
conda activate phylens-r
```

## Functions

| Function | Input | Return value |
| --- | --- | --- |
| `ranks(taxonomy, taxon, rank)` | OTT taxonomy file or data frame; root name or numeric OTT ID; rank | Data frame containing `id` and `ott_id`. |
| `focal(ott_id, min_focal_size = 100, max_focal_size = 10000)` | Individual OTT identifier and tip-count limits | List containing `tree`, `ott_id`, `node_id`, or `NULL` if ineligible. |
| `global(focal, min_external_ratio = 0.25, max_global_size = 25000, node_id = NULL)` | Focal result, or `phylo` with its synthetic node ID | List containing `tree`, `node_id`, `ott_id`, `external_ratio`, or `NULL` if ineligible. |
| `metadata(tree, ott_id = NULL, reference_ids = NULL)` | Tree or PhyLens result and optional reference IDs | One-row data frame of tree quality metrics. |
| `score(focal_metadata, global_metadata = NULL, p = 4)` | Focal and optional global metadata | One-row data frame containing `focal_score` and `combined_score`. |
| `visualize(focal, global, ...)` | Focal and global trees or PhyLens results | Plot and invisible highlighting metadata; `plot = FALSE` returns metadata without plotting. |

Function reference documentation is available with `help(package = "phylens")` and `?phylens::focal`, for example.

## Data

Download the [Open Tree Taxonomy](https://tree.opentreeoflife.org/about/taxonomy-version/ott3.7) archive when using `ranks()`. Keep the taxonomy outside the package repository. For example, from a terminal:

```bash
mkdir -p data
wget -O data/ott3.7.tgz https://files.opentreeoflife.org/ott/ott3.7/ott3.7.tgz
tar -xzf data/ott3.7.tgz -C data
```

`taxonomy.tsv` is used for enumerating groups. A numeric root OTT ID avoids the name-resolution API call. Focal and global tree retrieval use the online synthetic tree. When reference IDs are supplied to `metadata()`, that function does not require the taxonomy API. The package does not currently include an offline synthetic tree database.

## Usage

### Retrieve and evaluate a group

```r
library(phylens)

groups <- ranks("data/ott3.7/taxonomy.tsv", "Galliformes", "family")
id <- groups$ott_id[match("Phasianidae", groups$id)]
stopifnot(length(id) == 1L, !is.na(id))

f <- focal(id)
if (!is.null(f)) {
    g <- global(f)
    fm <- metadata(f)
    gm <- if (is.null(g)) NULL else metadata(g)
    print(score(fm, gm))
    if (!is.null(g)) visualize(f, g, type = "fan")
}
```

A focal tree is the synthetic subtree corresponding to a requested taxon; it is not guaranteed to contain only members of that taxon. A global tree is the smallest eligible ancestral subtree satisfying the minimum external ratio and maximum tip count. Retrieval may return `NULL` when a group fails the filters. Unexpected API errors propagate to the caller.

### Work with existing trees without the API

```r
f <- ape::read.tree(text = "((a_ott1,b_ott2),c_ott3);")
g <- ape::read.tree(text = "(((a_ott1,b_ott2),c_ott3),(d_ott4,e_ott5));")
fm <- metadata(f, reference_ids = 1:4)
gm <- metadata(g, reference_ids = 1:5)
score(fm, gm)

svg("example.svg", width = 8, height = 8)
visualize(f, g, type = "fan")
dev.off()
```

### Multiple groups

Each function works on an individual group or tree. Base R can apply functions sequentially:

```r
trees <- setNames(lapply(groups$ott_id, focal), groups$id)
trees <- Filter(Negate(is.null), trees)
contexts <- lapply(trees, global)
fm <- lapply(trees, metadata)
gm <- lapply(contexts, function(x) if (is.null(x)) NULL else metadata(x))
scores <- Map(score, fm, gm)
```

Do not remove missing global results independently of the focal list, since their positions identify the matching groups. For large-scale studies, use PhyLens Query instead of manually scheduling API requests.

## Quality assessment

For the set of unique terminal OTT identifiers represented in a tree $T$ and the reference terminal identifier set $A$, coverage is the fraction of $A$ represented in $T$, and purity is the number of shared IDs divided by the total number of tree tips (including tips without an OTT identifier). For a tree with $n$ tips and $b$ internal nodes having at least two children, resolution is $(b-1)/(n-2)$ for $n>2$. Coverage or purity is `NA` if no reference taxon or terminal reference IDs are available; resolution is `NA` for trees with at most two tips.

The quality score is the inverted normalized Minkowski distance from an ideal vector of ones:

$$
Q=1-\left(\frac{1}{k}\sum_{i=1}^{k}(1-x_i)^p\right)^{1/p},\qquad p\geq 1.
$$

The focal score combines focal coverage, purity and resolution ($k=3$). The combined score adds global resolution ($k=4$). Required missing metrics yield `NA` for the affected score. These scores are screening criteria, not estimates of phylogenetic accuracy, branch support or statistical confidence.

## Development and testing

The package follows the standard R package layout: `R/` contains the scientific functions, `man/` the generated documentation, `tests/` the tests, and `DESCRIPTION` and `NAMESPACE` the package metadata and exports. To work on the package in a local development checkout:

```r
devtools::load_all()
devtools::document()
devtools::check()
```

The offline smoke tests exercise taxonomic enumeration, metadata, scoring and visualization using artificial trees, without querying Open Tree of Life. Run after installing the package:

```bash
Rscript tests/smoke.R
```

## Reproducibility and limitations

Record the package release or commit, the R version and dependency versions, the local OTT release and the synthetic tree and taxonomy API versions when using online retrieval. Pinning the package does not pin the online data. Trees may contain polytomies, lack branch lengths, or disagree with the taxonomic hierarchy. Archive the retrieved trees and metadata with the analysis. No universal score threshold is imposed.

## References

- Hinchliff et al. (2015). Synthesis of phylogeny and taxonomy into a comprehensive tree of life. *PNAS*. [doi:10.1073/pnas.1423041112](https://doi.org/10.1073/pnas.1423041112).
- Michonneau, Brown & Winter (2016). rotl: an R package to interact with the Open Tree of Life data. *Methods in Ecology and Evolution*. [doi:10.1111/2041-210X.12593](https://doi.org/10.1111/2041-210X.12593).
- Use `citation("ape")` for the citation of the installed version of `ape`. When reporting results, identify the PhyLens release or commit and the OTT release.
