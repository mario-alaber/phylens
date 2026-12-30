# Offline smoke tests. Run after installing the package:
# Rscript tests/smoke.R
library(phylens)

# Taxonomy traversal, including duplicate names and unrelated taxa.
tax <- data.frame(
    ott_id = 1:8,
    parent_id = c(NA, 1, 1, 2, 2, 3, 5, NA),
    name = c("Root", "Order A", "Order B", "Family A", "Family A",
             "Family B", "Species A", "Unrelated"),
    rank = c("class", "order", "order", "family", "family", "family",
             "species", "family")
)
r <- ranks(tax, 1, "family")
stopifnot(identical(r$id, c("Family_A_ott4", "Family_A_ott5", "Family_B")),
          identical(r$ott_id, 4:6), nrow(ranks(tax, 1, "genus")) == 0L)

# Check the actual OTT pipe-separated input pathway, including final pipe.
path <- tempfile(fileext = ".tsv")
writeLines(c("uid\t|\tparent_uid\t|\tname\t|\trank\t|\tflags\t|\t",
             "1\t|\t\t|\tRoot\t|\torder\t|\t\t|\t",
             "2\t|\t1\t|\tFamily A\t|\tfamily\t|\t\t|\t",
             "3\t|\t2\t|\tSpecies A\t|\tspecies\t|\t\t|\t"), path)
r <- ranks(path, 1, "family")
stopifnot(nrow(r) == 1L, r$id == "Family_A", r$ott_id == 2)
unlink(path)

# Resolution of a fully resolved tree and a star tree.
f <- ape::read.tree(text = "((a_ott1,b_ott2),c_ott3);")
g <- ape::read.tree(text = "(((a_ott1,b_ott2),c_ott3),(d_ott4,e_ott5));")
star <- ape::read.tree(text = "(a_ott1,b_ott2,c_ott3,d_ott4);")
m <- metadata(f, reference_ids = 1:4)
stopifnot(m$n_tips == 3, m$taxonomic_coverage == .75,
          m$taxonomic_purity == 1, m$resolution_ratio == 1,
          metadata(star)$resolution_ratio == 0,
          is.na(metadata(ape::read.tree(text = "(a,b);"))$resolution_ratio))

# Non-OTT tips remain in the denominator of purity.
mixed <- ape::read.tree(text = "(a_ott1,b_ott2,mrcaott1ott2);")
stopifnot(metadata(mixed, reference_ids = 1:2)$taxonomic_purity == 2/3)

# Both scores, including absent global data and the extreme p case.
s <- score(m, metadata(g), p = 4)
stopifnot(isTRUE(all.equal(s$focal_score, 1 - (.25^4/3)^(1/4))),
          isTRUE(all.equal(s$combined_score, 1 - (.25^4/4)^(1/4))),
          is.na(score(m)$combined_score),
          is.na(score(metadata(f))$focal_score),
          score(m, p = 10000)$focal_score >= .75)
ideal <- data.frame(taxonomic_coverage = 1, taxonomic_purity = 1,
                    resolution_ratio = 1)
stopifnot(score(ideal, ideal)$focal_score == 1,
          score(ideal, ideal)$combined_score == 1)

# No graphics device is needed for edge selection.
v <- visualize(f, g, plot = FALSE)
stopifnot(v$monophyletic, length(v$focal_tips) == 3L,
          length(v$focal_edges) == 5L)
# Match by ID rather than by the spelling of the name.
f$tip.label[1] <- "renamed_ott1"
stopifnot(visualize(f, g, plot = FALSE)$monophyletic)
# Disjoint tips should not colour an intervening external branch.
disjoint <- ape::read.tree(text = "(a_ott1,d_ott4);")
v <- suppressWarnings(visualize(disjoint, g, plot = FALSE))
stopifnot(!v$monophyletic, length(v$focal_edges) == 2L)
missing <- ape::read.tree(text = "(a_ott1,z_ott999);")
stopifnot(inherits(try(visualize(missing, g, plot = FALSE), silent = TRUE), "try-error"))

# API calls (focal/global and metadata with OTT) are deliberately not run
# by this offline test. See the online example in README.md.
message("Offline PhyLens smoke tests passed.")
