# boostmtree: Cleveland Clinic Foundation patched fork

## What this is

This is a fork of [`kogalur/boostmtree`](https://github.com/kogalur/boostmtree).
It began as one correctness fix and now also carries bug fixes and performance
work. [`boostmtree/NEWS.md`](boostmtree/NEWS.md) lists every change by release.

The correctness fix (2.0.1): in upstream `boostmtree`, fitting with
`cv.flag = TRUE` skipped the in-sample `l.pred`/`mu` refresh inside the boosting
loop. The in-sample residuals therefore never shrank: `phi` inflated, the ridge
penalty `lambda` collapsed by roughly three orders of magnitude, and every
boosting step contributed a same-sized terminal-node coefficient, so the linear
predictor accumulated `M` unshrunk increments and diverged linearly in `M`.
Anything that reads the non-cross-validated path (`predict(..., use.cv.flag =
FALSE)`, `partial.plot()`, `vimp()`) was affected. The `cv.flag = FALSE` path
was never wrong and is bit-identical before and after the fix.

Since then:

* **2.0.2:** `na.action = "na.omit"` is accepted, and `vimp(joint = TRUE)` no
  longer fails.
* **2.0.4 to 2.0.7:** cross-validated fits can run the out-of-bag update on
  several cores (`boostmtree.control(cv.cores = )`), each core holds far less
  memory, and each forked worker runs its BLAS on one thread.
* **2.0.8:** `predict(partial = TRUE)` and `partial.plot()` no longer run out of
  memory on long time grids, and `boostmtree()` and `partial.plot()` take a
  `progress` callback.
* **2.0.9:** a fitted object holds 60% to 70% less memory per boosting
  iteration.
* **2.0.10:** for an `na.omit` fit, `predict(x = )` and `partial = TRUE` drop
  rows of `x` with a missing covariate (with a warning) instead of stopping, and
  `boostmtree.control(cv.cores = )` rejects values that are not a whole number.
* **2.0.11:** `partial.plot()` predicts only at the chosen time points, and a
  cross-validated prediction walks each step's out-of-bag list once. On a
  6250-subject fit with 10,940 distinct echo times, one `partial.plot()` step
  went from 264 s to 42 s. Curves match 2.0.10 (on Linux an occasional value
  can differ in the last digit, about 1e-17).
* **2.0.12:** stored trees no longer carry randomForestSRC's working frame or
  the fitting function's frame, which under randomForestSRC 3.9.0 and earlier
  made a saved fit several times its in-memory size (one study fit: 630 MB in
  memory, 2.82 GB on disk). Fits made with randomForestSRC 3.10.0 are unchanged.
* **2.0.13:** a fixed `boostmtree.control(seed = )` draws a fresh subsample at
  each boosting iteration. It used to draw the same one every time, so under
  `cv.flag = TRUE` about 63% of subjects were never out of bag and their
  cross-validated `mu` was a flat line. Seeded fits change; fits without a
  seed are bit-identical to 2.0.12.
* **2.0.14:** `predict(use.cv.flag = TRUE)` returns cross-validated curves on
  the time grid (`muhat`, `prob.hat.class`, `time.grid`), which were `NULL`,
  consistent with `mu` at the visit times. They are out of bag per boosting
  iteration, not held out: a subject still shapes the trees through the shared
  gradients and `m.opt`, so they suit fit and calibration checks, not
  counterfactual predictions. Predictions without `use.cv.flag` are unchanged.

Apart from 2.0.13 and 2.0.14, the performance releases leave results unchanged, bit for bit. The package
itself lives in the [`boostmtree/`](boostmtree) subdirectory of this repository.

## Install

```r
remotes::install_github("ehrlinger/boostmtree_src",
                        subdir = "boostmtree",
                        ref    = "v2.0.14-ccf")
```

A `vX.Y.Z-ccf` tag is cut for each release, and this line is updated to match
the `Version:` in `boostmtree/DESCRIPTION`. If the `v2.0.14-ccf` tag is not yet published, install from the branch instead,
or from a local clone with `remotes::install_local("boostmtree")` run from the
repository root. Check the
[tags page](https://github.com/ehrlinger/boostmtree_src/tags) for what is
currently available.

## Verify your machine reproduces the reference fit

This matters. `boostmtree` obtains terminal-node memberships from
`randomForestSRC::predict.rfsrc(..., ptn.count = k)$ptn.membership`.
`DESCRIPTION` only requires `randomForestSRC (>= 3.5.0)`, but every verification
run for this fork was done against **randomForestSRC 3.6.2, R 4.6.1, macOS
arm64**. A different `randomForestSRC` can partition the covariate space
differently, which changes `gamma`, which changes the fitted values, silently,
with no error raised. Run the check before you trust any numbers:

```sh
Rscript tools/baseline/reproducibility-check.R
```

It refits the committed fixed-seed reference model, compares all five
fingerprint components (`mu`, `lambda`, `gamma`, `phi`, `rho`) against
`tools/baseline/baseline-cvflag-false.rds` at `1e-8` relative tolerance, prints
your R version, platform, `boostmtree`/`randomForestSRC`/`nlme` versions and
BLAS, and exits non-zero on any divergence. The tolerance is deliberately loose
enough to absorb legitimate last-bit differences from a different BLAS/LAPACK or
CPU, and far tighter than the O(1) shift a different tree partition would cause.

**If it fails:** your environment does not reproduce the reference fit, and
fitted values from this installation may differ from the verified results. Do
not proceed on those numbers. Compare the printed environment against the
reference, pin `randomForestSRC` to the reference version
(`remotes::install_version("randomForestSRC", version = "3.6.2")`), and re-run.
If it still fails with `randomForestSRC` pinned, report the full output to the
package maintainer rather than using the build.

**Known failure, November 2026:** on a machine with `randomForestSRC` 3.10.0
(the current CRAN release) and `nlme` 3.1-172, the check fails on all five
components. The baseline was recorded with `randomForestSRC` 3.6.2 and `nlme`
3.1-169. Every fork release from 2.0.1 to 2.0.9 fails the same way, so no change
between fork releases explains the mismatch, but which dependency difference
causes it has not been isolated. Follow the guidance above: pin
`randomForestSRC` 3.6.2 and re-run before trusting any numbers.

(`tools/baseline/compare.R` is a different tool: it uses `identical()` and is for
proving a code change moved nothing *on one machine*. It is not appropriate
across machines.)

## Performance: cross-validated fits

`cv.flag = TRUE` is the expensive part of a fit. Each boosting step refits the
terminal nodes once for every out-of-bag subject, so its cost grows with the
square of the number of subjects. Give it several cores with
`boostmtree.control(cv.cores = )`; results are identical for any core count.
Windows cannot fork and uses one core.

`cv.cores` does not cap `randomForestSRC`, which grows each tree on every core
of the host unless `options(rf.cores = )` or the `RF_CORES` environment variable
is set. Set it to the same value before the fit:

```r
options(rf.cores = 4)
```

On a shared server (1,000 simulated patients, `cv.cores = 4`, M = 30), the fit
without it peaked at 229 threads; with `rf.cores` set to 4 it peaked at 9 and
used about 30% less CPU, with identical fitted values. The tree is grown and
the out-of-bag update runs at different times, so the two settings do not add.

Once cross-validation has chosen the number of boosting steps (`fit$m.opt`), a
`cv.flag = FALSE` refit at that `M` is faster to work with for `predict()` and
`partial.plot()`. Keep the `cv.flag = TRUE` fit for `vimp()` of a fitted object,
which needs its out-of-bag coefficients and stops on a `cv.flag = FALSE` fit.

```r
cvfit <- boostmtree(x, tm, id, y, family = "continuous", M = 500, cv.flag = TRUE,
                    control = boostmtree.control(cv.cores = 4))
fit   <- boostmtree(x, tm, id, y, family = "continuous", M = cvfit$m.opt,
                    cv.flag = FALSE)
imp   <- vimp.boostmtree(cvfit)
```

## Warning: re-derive results from any pre-fix `cv.flag = TRUE` fit

`err.rate`, `m.opt`, `rmse` and `mu` produced by a `cv.flag = TRUE` fit from an
**unpatched** `boostmtree` are affected by the bug and must be **re-derived with
this build, not carried over**. That includes any saved `.rds` fit objects,
cached model selections, and any `M` chosen from a pre-fix cross-validation
curve. Refit from the data.

### If you used `hvtiBoostmtree`

`ehrlinger/hvtiBoostmtree` was an earlier internal fork, from the
`kogalur/boostmtree` v1.5.1 lineage. It carries the same bug, unfixed
(`R/boostmtree.R:1308` in its v2.0.1), and the repository was deleted on
2026-11-18. Deleting it does not correct finished work.

**If you ran an analysis with it using `cv.flag = TRUE`, audit it.** Everything
that read the stored terminal-node coefficients (`gamma`) returned values far
outside the observed response range, with no error: `predict(use.cv.flag =
FALSE)`, `partialPlot()`, `marginalPlot()`, `muhat`, and `vimp()` on the
non-cross-validated path. Refit with this build, where those functions are
`partial.plot()` and `marginal.plot()`.

## Continuous integration

* `.github/workflows/R-CMD-check.yaml`: `R CMD check --as-cran` on
  ubuntu/macos/windows, R release, including the `testthat` suite.
* `.github/workflows/install-smoke.yaml`: installs the package from the
  subdirectory the way a consumer would and runs `tools/smoke/install-smoke.R`,
  a small fixed-seed `cv.flag = TRUE` fit whose `predict(use.cv.flag = FALSE)`
  output must stay inside a sane band around the observed response range.

Both live at the repository root and are outside the package build, so nothing
here ships in the tarball.
