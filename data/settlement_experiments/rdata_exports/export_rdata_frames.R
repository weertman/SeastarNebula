args <- commandArgs(trailingOnly = TRUE)
rdata_path <- args[[1]]
out_dir <- args[[2]]
load(rdata_path)
objects <- ls()
rows <- list()
idx <- 1
safe_name <- function(x) {
  y <- tolower(gsub("[^A-Za-z0-9]+", "_", x))
  y <- gsub("^_+|_+$", "", y)
  if (nchar(y) == 0) y <- "unnamed"
  y
}
for (nm in objects) {
  obj <- get(nm)
  attrs <- attributes(obj)
  classes <- attrs$class
  class_text <- if (is.null(classes)) typeof(obj) else paste(classes, collapse = ";")
  if (!is.null(classes) && "data.frame" %in% classes) {
    out_name <- paste0(safe_name(nm), ".csv")
    out_path <- file.path(out_dir, out_name)
    write.csv(obj, out_path, row.names = FALSE, na = "")
    rows[[idx]] <- data.frame(
      object_name = nm,
      class = class_text,
      n_rows = nrow(obj),
      n_columns = ncol(obj),
      columns = paste(names(obj), collapse = ";"),
      export_path = out_path,
      stringsAsFactors = FALSE
    )
    idx <- idx + 1
  }
}
inventory <- if (length(rows)) do.call(rbind, rows) else data.frame(
  object_name=character(), class=character(), n_rows=integer(),
  n_columns=integer(), columns=character(), export_path=character()
)
write.csv(inventory, file.path(out_dir, "inventory.csv"), row.names = FALSE, na = "")
