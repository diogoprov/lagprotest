## Submission

This is an update of lagprotest (version [VERSION], replacing 0.9.1, which
was published on CRAN on 2026-12-15).

Changes since 0.9.1 are listed in NEWS.md. In short:

* `lagged_protest()` gives a message when a strong linear time trend is
  present in `X` or `Y`, and when `X` or `Y` is a `ts`, `zoo` or `xts`
  object whose time attributes are not kept.
* With `permutation = "cyclic"`, an invalid `nperm` is now an error
  instead of being silently ignored.
* Conformity with the rOpenSci standards for statistical software is
  documented with `srr` tags; documentation and tests were extended.

## R CMD check results

[TO FILL after the final checks: errors | warnings | notes, with the text
of any NOTE.]

If the incoming check flags "Peres" and "Neto" in DESCRIPTION as possibly
misspelled: these are not misspellings, they are the surname of Pedro
Peres-Neto, co-author of a cited reference (Peres-Neto and Jackson 2001).

## Test environments

[TO FILL with the checks run on this version:]

* local: macOS, R [version] (`R CMD check --as-cran`)
* GitHub Actions: macOS (release), Windows (release), Ubuntu (devel,
  release, oldrel-1)
* win-builder: R-devel and R-release
* R-hub: Linux, Windows, macOS and macOS arm64 (R-devel), plus clang ASAN
  and valgrind

## Notes for the reviewers

* `elpa_blocks()` downloads a public data archive (SiBBr IPT, CC BY-NC 4.0)
  to `tempdir()` unless the user gives a `path`. Its example needs an
  internet connection, so it runs only in
  interactive sessions (`@examplesIf interactive()`); its tests use a small
  local archive or mock the download and never access the network.
* `lakewa_blocks()` uses a data set from the suggested package MARSS and
  stops with an informative message when MARSS is not installed; its
  example (`@examplesIf`) and tests are skipped in that case.

## Downstream dependencies

There are currently no downstream dependencies for this package (checked
with `tools::package_dependencies(reverse = TRUE)` on 2026-12-18).
