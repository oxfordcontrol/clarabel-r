## Author: Hiroaki Yutani in the string2path package
## Modifications: naras@stanford
##
## Run from the package root after unpacking src/rust/vendor.tar.xz into
## src/rust/vendor. Writes inst/AUTHORS and LICENSE.note.

rlang::check_installed("RcppTOML")
rlang::check_installed("stringr")

library(RcppTOML)

## Update inst/AUTHORS

VENDOR_PATH <- "src/rust/vendor"
manifests <- list.files(VENDOR_PATH, pattern = "Cargo.toml", recursive = TRUE)
manifests <- stringr::str_extract(manifests, "^[^/]+/Cargo\\.toml$")
manifests <- manifests[!is.na(manifests)]
l <- lapply(manifests, \(x) RcppTOML::parseTOML(file.path(VENDOR_PATH, x))$package)

names <- vapply(l, \(x) x[["name"]], FUN.VALUE = character(1L))
versions <- vapply(l, \(x) x[["version"]], FUN.VALUE = character(1L))

authors <- vapply(l, \(x) {
  # Remove email addresses
  authors <- stringr::str_remove(x[["authors"]], "\\s+<.+>")
  paste(authors, collapse = ", ")
}, FUN.VALUE = character(1L))

licenses <- vapply(l, \(x) x[["license"]], FUN.VALUE = character(1L))

dir.create("inst", showWarnings = FALSE)

cat("The authors of the dependency Rust crates:

", file = "inst/AUTHORS")

authors_flattened <- vapply(stringr::str_split(authors, ",\\s+"), \(x) {
  paste(x, collapse = "\n  ")
}, FUN.VALUE = character(1L))

cat(paste(
  names, " (version ", versions, "):\n  ",
  authors_flattened,
  "\n",
  sep = "",
  collapse = "\n"
), file = "inst/AUTHORS", append = TRUE)

## Update LICENSE.note

## The summary is computed from the crates' own license fields, so that it
## cannot fall behind the vendored set. Crates spell the same choice in
## several ways ("MIT/Apache-2.0", "Apache-2.0 OR MIT", ...): a plain list of
## alternatives is put in one order; anything else is kept as written.
normalize_license <- function(x) {
  if (grepl("[()]|\\bAND\\b", x)) return(x)
  alternatives <- strsplit(x, "\\s*/\\s*|\\s+OR\\s+")[[1L]]
  first <- c("MIT", "Apache-2.0")
  ordered <- c(intersect(first, alternatives), sort(setdiff(alternatives, first)))
  paste(ordered, collapse = " OR ")
}
normalized <- vapply(licenses, normalize_license, FUN.VALUE = character(1L))
by_license <- split(names, normalized)
by_license <- by_license[order(-lengths(by_license), names(by_license))]
summary_lines <- vapply(names(by_license), \(lic) {
  crates <- by_license[[lic]]
  what <- if (length(crates) > 5L) {
    paste(length(crates), "crates")
  } else {
    paste(crates, collapse = ", ")
  }
  if ("unicode-ident" %in% crates) what <- paste(what, "[1]")
  paste0("  ", lic, ": ", what)
}, FUN.VALUE = character(1L))

cat("This package contains the Rust source code of its dependencies in
src/rust/vendor.tar.xz. The package is always compiled from these sources.
The authors and the licenses of the crates are listed below. In summary
(license: crates under it):

", paste(summary_lines, collapse = "\n"), "

[1]: The unicode-ident crate contains tables generated from the Unicode
     Character Database, to which the Unicode-3.0 license applies as well.
     Please refer to the License section of the crate's README
     (https://crates.io/crates/unicode-ident) for the details.

The clarabel crate in the archive is not the crates.io release. It is
Clarabel.rs v0.11.1 with one change by Balasubramanian Narasimhan: the 'sdp-r'
feature passes Fortran's hidden string lengths to R's BLAS and LAPACK. The
change adds src/algebra/dense/blas/rblas.rs and modifies mod.rs and traits.rs
in the same directory; each of the three files carries a notice. The source
is tag clarabel-r-0.11.4 (commit 303537b) of
https://github.com/bnaras/Clarabel.rs, and the change is proposed upstream as
https://github.com/oxfordcontrol/Clarabel.rs/pull/253.

===============================

", file = "LICENSE.note", sep = "")

cat(paste(
  "Name:    ", names,    "\n",
  "Files:   vendor/", names,    "/*\n",
  "Authors: ", authors,  "\n",
  "License: ", licenses, "\n",
  sep = "",
  collapse = "\n------------------------------\n\n"
), file = "LICENSE.note", append = TRUE)
