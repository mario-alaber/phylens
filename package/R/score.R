#' Calculate PhyLens quality scores
#'
#' Compute one minus the normalized Minkowski distance from an ideal vector
#' of ones. The focal score uses coverage, purity and focal resolution;
#' the combined score additionally uses global resolution.
#'
#' @param focal_metadata One-row data frame or named list of focal metadata.
#' @param global_metadata One-row data frame or named list of global metadata,
#'   or NULL when a global tree is unavailable.
#' @param p Minkowski exponent (finite and >= 1).
#' @return A one-row data frame with focal_score and combined_score.
#'   Missing required metrics produce NA for the corresponding score.
#' @export
#' @examples
#' m <- data.frame(taxonomic_coverage = 0.8, taxonomic_purity = 1,
#'                 resolution_ratio = 0.9)
#' score(m)
score <- function(focal_metadata, global_metadata = NULL, p = 4) {
    if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p < 1) {
        stop("p must be a finite number >= 1.")
    }

    metric <- function(x, name) {
        if (is.null(x)) return(NA_real_)
        if (!is.list(x) || (is.data.frame(x) && nrow(x) != 1L)) {
            stop("Metadata must be a one-row data frame or a named list.")
        }
        value <- x[[name]]
        if (is.null(value)) return(NA_real_)
        if (length(value) != 1L) stop("Expected one value for ", name, ".")
        if (is.na(value)) return(NA_real_)
        if (!is.numeric(value) || !is.finite(value) || value < 0 || value > 1) {
            stop(name, " must be numeric and within [0, 1].")
        }
        value
    }

    quality <- function(values) {
        if (anyNA(values)) return(NA_real_)
        deficits <- 1 - values
        scale <- max(deficits)
        if (scale == 0) return(1)
        # Algebraically equivalent to 1 - mean(deficits^p)^(1/p),
        # but stable even for large values of p.
        1 - scale * mean((deficits / scale)^p)^(1 / p)
    }

    values <- c(metric(focal_metadata, "taxonomic_coverage"),
                metric(focal_metadata, "taxonomic_purity"),
                metric(focal_metadata, "resolution_ratio"))
    focal_score <- quality(values)
    combined_score <- quality(c(values, metric(global_metadata, "resolution_ratio")))

    data.frame(focal_score, combined_score)
}
