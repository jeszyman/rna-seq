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
