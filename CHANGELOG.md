SPGBox.jl Changelog
===================

[badge-feature]: https://img.shields.io/badge/Feature-green.svg
[badge-bugfix]: https://img.shields.io/badge/BUGFIX-yellow.svg
[badge-info]: https://img.shields.io/badge/Info-gray.svg

Version 0.7.6-DEV
-------------

Version 0.7.5
-------------
- ![BUGFIX][badge-bugfix] With `project_x0=false`, a feasible initial point is no longer rejected: the upper bound check compared the initial point with the *lower* bound, which rejected any point above it and raised a `MethodError` if no lower bound was given.
- ![BUGFIX][badge-bugfix] `nfevalmax` is no longer exceeded, and the reported `nfeval` on reaching it is exact: previously the limit was checked after the trial evaluation, so `nfevalmax + 1` evaluations were performed and reported.
- ![BUGFIX][badge-bugfix] The objective function is no longer evaluated an extra, uncounted time to obtain the type of its output. That evaluation was also performed at the initial point *before* it was projected onto the bounds, thus at a possibly infeasible point. The reported `nfeval` is unchanged, and `VAux` accepts the gradient array with the new `g` keyword argument.

Version 0.7.4
-------------
- ![FEATURE][badge-feature] Add the optional Optimization.jl interface through `SPGBoxOpt`, including box bounds and common solve options.
- ![BUGFIX][badge-bugfix] The iteration counter `nit` no longer counts the initial point: `nitmax = N` now allows `N` iterations (previously `N - 1`), and the reported `nit` is one less than before.
- ![INFO][badge-info] Document Optimization.jl usage and add a benchmark against other box-constrained solvers.

For older versions check the release log.
