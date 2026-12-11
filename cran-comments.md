## Resubmission

The first upload of 0.11.4 failed to install on
r-devel-linux-x86_64-debian-clang with `ld: cannot find -lFortranRuntime`.
The vendored Rust crate `r-src` 0.2.2 replaced `-lflang_rt.runtime` from R's
`FLIBS` with library names that do not exist with LLVM Flang 23. This
upload vendors `r-src` 0.2.3, which passes the names on as R reports them.
Nothing else has changed.

## R CMD check results

- Note `Size of tarball is: 6016083 bytes`: This is due to vendored Rust sources (size 5.6Mb)

