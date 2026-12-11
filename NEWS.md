## Version 0.6.0

* Date: 2026-12-10
* Added `km_correction = TRUE` to `AURMC()` and `CompareAURMCs()` to account for the size of each terminal-event jump in the Kaplan-Meier influence calculation. The small-hazard approximation remains the default.
* Accelerated estimation and inference by avoiding dense subject-by-time matrices in Rcpp, reusing influence values for multiplier inference, and streamlining automatic censoring.
* `Interpolate()` keeps baseline and end-of-follow-up rows with missing outcomes, and preserves measured values at exact grid times when a neighboring outcome is missing.
* Curve evaluation excludes outcomes after follow-up ends, including when the evaluation grid skips a censoring time.
* Added regression tests for the Kaplan-Meier correction, missing outcomes at follow-up endpoints, and off-grid censoring.

## Version 0.5.0

* Date: 2026-10-06
* Use the standard left-limit Kaplan-Meier probability, $\hat S(t-)$,
  consistently in the estimator and influence function.
* Aligned influence-function inference with the selected integration method.
* Added validation for identifiers, event records, truncation times, and other
  estimator inputs.
* Use the common follow-up support by default for two-sample comparisons.
* Improved package metadata, documentation, portability, and tests.

## Version 0.4.0

* Date: 2024-11-09
* Added vignette describing the estimator.
* Added ability to specify the type of sum used to calculate the AURMC.
