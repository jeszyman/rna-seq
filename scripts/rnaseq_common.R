# Functions shared by the exploratory and differential expression scripts.
# Tangled from rna-seq.org. Edit the org file, not this file.

# Read a merged featureCounts table (Geneid, then one column per library) into
# a matrix with genes in rows. Column names stay as written, so a library id
# that starts with a digit or holds a hyphen is not changed.
read_count_matrix <- function(path) {
  cts <- read.delim(path, check.names = FALSE, comment.char = "#")
  count_mat <- as.matrix(cts[, -1, drop = FALSE])
  rownames(count_mat) <- cts[[1]]
  count_mat
}

# Return the sample-sheet rows of the libraries in library_ids, in that order,
# with library_id as row names. The count matrix of an experiment holds a
# subset of the sample sheet, and its columns set the order.
match_samples <- function(samples, library_ids) {
  if (!"library_id" %in% colnames(samples)) {
    stop("the sample sheet has no library_id column")
  }
  missing <- setdiff(library_ids, samples$library_id)
  if (length(missing) > 0) {
    stop("libraries of the count matrix are not in the sample sheet: ",
         paste(missing, collapse = ", "))
  }
  repeated <- unique(samples$library_id[duplicated(samples$library_id)])
  repeated <- intersect(repeated, library_ids)
  if (length(repeated) > 0) {
    stop("the sample sheet lists a library more than once: ",
         paste(repeated, collapse = ", "))
  }
  matched <- as.data.frame(samples[match(library_ids, samples$library_id), , drop = FALSE])
  rownames(matched) <- matched$library_id
  matched
}

# Return the name of the design coefficient that tests test_level against
# ref_level of one factor: the factor name followed by the test level. That
# coefficient is the contrast only in a design with an intercept in which
# ref_level is the first level of the factor. Any other case stops the script.
contrast_coefficient <- function(design, samples, contrast) {
  factor_name <- contrast[1]
  test_level <- contrast[2]
  ref_level <- contrast[3]
  if (!factor_name %in% colnames(samples)) {
    stop("the sample sheet has no column ", factor_name)
  }
  factor_levels <- levels(factor(samples[[factor_name]]))
  for (level in c(test_level, ref_level)) {
    if (!level %in% factor_levels) {
      stop("the experiment has no library with ", factor_name, " = ", level,
           " (levels: ", paste(factor_levels, collapse = ", "), ")")
    }
  }
  coef_name <- paste0(factor_name, test_level)
  ref_name <- paste0(factor_name, ref_level)
  if (factor_levels[1] != ref_level || !coef_name %in% colnames(design) ||
        ref_name %in% colnames(design)) {
    stop("the design has no coefficient that tests ", test_level,
         " against the reference level ", ref_level, " of ", factor_name,
         ". The reference level must be the first level of the factor in a design with an intercept",
         " (levels: ", paste(factor_levels, collapse = ", "),
         "; design columns: ", paste(colnames(design), collapse = ", "), ")")
  }
  coef_name
}
