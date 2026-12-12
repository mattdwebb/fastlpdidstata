# Prepared scalar LP-DiD

The internal scalar path caches actual panel lead/lag matches, outcome differences,
and covariate lags. It retains actual gaps in the panel calendar. Treatment
switches, clean-control eligibility, regression adjustment, and pooling weights
are recalculated for each assignment and deleted-cluster sample.

`scalaronly` suppresses unrequested horizon calculations; `pointonly` additionally
skips the analytic variance work. Ordinary estimation keeps its existing output.
The suite uses this preparation for scalar randomization and deletion estimates.
Native studentization recomputes the analytic standard error for each assignment.

Validation compares the prepared and transparent calculations under the same
assignments and physical cluster deletions, including weighted/covariate cases,
support changes, and numerical edge cases. No assignment-dependent nuisance
model, control set, or aggregation denominator is assumed to remain fixed merely
because the underlying observations have not changed.

Timings depend on sample size, event windows, and the requested inference. These
shortcuts do not imply a speed gain for every supported specification.
