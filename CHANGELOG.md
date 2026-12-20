# Changelog

All notable changes to peerpick. Dates are the day the work landed locally.

## 0.2.0 — 2026-12-20

New: pruning rules, a status for every unit, checks, and a ledger file;
factors and the outcome path matched together. `peermatch` 0.3.0 now runs
through this release.

- `ledger()` checks its path before any work: a missing folder stops with
  error 603 and says so, and an existing file without `replace` stops with
  602.
- `peerpick stability` without `outcome()` shows overlap only, with no empty
  gap column.
- The outlier test runs in Mata and no longer moves the random-number state
  (`hadimvo` draws `uniform()`, so every call used to change what `set seed`
  gives later). Up to 5,000 units in scope it is Hadi's test with `hadimvo`'s
  algorithm (the same flags and distances on 14 test data sets). Above 5,000 it
  is BACON (Billor, Hadi, and Velleman 2000), matching `mvBACON` in R's
  robustX on 11 test data sets: a full call on 50,000 units takes 0.3
  seconds, against 523 with `hadimvo`. `r(outlier_test)` says which ran.
  robustX, not Weber's Stata `bacon` 1.0.1, is the reference: `bacon` compares
  the unsquared distance with an unsquare-rooted chi-squared quantile (on
  `auto` it flags 0 cars where `mvBACON` and `hadimvo` flag 14), uses
  $1-\alpha$ instead of $1-\alpha/N$, and never drops a unit from the clean
  subset. The README gives the formulas and the tests.
- Test files now carry the package prefix (`peerpick_test01_methods.do` ...
  `peerpick_runall.do`), because SSC stores every package's files in shared
  folders by first letter.
- `r(prune_note)`: a one-line summary of the pruning counts for a graph note
  or dashboard label; the `graph` option adds it to its note, titles the graph
  with the focal unit's name, and puts the legend below the plot.
- `prune()` drops units before picking, only when asked: `size(var #)`,
  `flag(var)`, and `outliers[(#)]` (Hadi test through `hadimvo`, cross-section
  only). Missing values are always dropped, now counted by variable, and a
  focal unit with a missing value stops with error 416.
- New variable `pp_status` (codes 1 to 11, value label `pp_status`) for every
  unit in scope: focal, peer, candidate not picked, outside the stratum,
  pruned for missing, size, outlier, flag, or distance, excluded, outside the
  cell or cluster or list. `pp_dist` is now kept for every eligible
  candidate; `pp_rank` stays on the peers.
- The output adds `pruning rules:`, `units:` (counts by status and reason; a
  rule you asked for is listed even when it drops no one), `support:`, and one
  `check:` line per condition: `range`, `support`, `shortfall`, `sparse`
  (`mincell()`), `outliers`, `focal_outlier`, `collinear`, `fallback`,
  `weights`, `noconverge`, `outlier_skipped`, `focal_size`, `focal_flag`.
  `nochecks` turns the default outlier test and the check lines off.
- `ledger(file[, replace])` writes one row per unit (`.dta` or `.csv`) with
  the status code and text, the reason, rank, distance, weight, outlier flag,
  factors, and the settings of the call.
- `covariance(sample|pool)`. The default is now `sample`: the Mahalanobis
  covariance and the Euclidean SDs come from every unit left after `if`/`in`,
  missing values, and pruning, not only from the focal unit's stratum.
  **This changes results when `strata()` is used**; `covariance(pool)`
  reproduces 0.1.x. Without `strata()` nothing changes.
- `path(varlist)` and `pathweight(#)` add the pre-period outcome path to the
  `knn` distance; `method(trajectory)` now uses factors in the distance the
  same way (they were only reported before).
- `r(peers)` lists the peers nearest first (by `pp_rank`; ties and unranked
  peers by id). Before, it was sorted by id.
- The subcommands stop with error 459 when a variable the last call names has
  changed or is gone since that call, instead of replaying on different data.
  Sorting, new variables, and changes to other variables are fine.
- `method(trajectory)` lists the outcome at each window period in the balance
  table, as `knn` lists the `path()` columns. `factorsonly` matches a
  trajectory call on the factors alone; `stability` uses it.
- `exclude()` and `dropfactor()` are documented.
- `caliper()` must be positive; the note gives the nearest candidate's
  distance when the caliper leaves fewer than k.
- Constant and collinear factors are named in a check line.
- `peerpick spec`, `placebo`, and `stability` count reruns that fail
  (`r(n_failed)`) instead of skipping them silently, keep the call's pruning
  rules, and do not rewrite the ledger. `stability` adds `covariates_only` and
  `path_only` rows when there is a path (`path()`, or `method(trajectory)`
  with factors), and a `shared` column in `r(dropfactor)`.
- New stored results: `r(k_asked)`, `r(N_scope)`, `r(N_pruned)`,
  `r(pruned_missing)`, `r(pruned_size)`, `r(pruned_flag)`,
  `r(pruned_outlier)`, `r(pruned_distance)`, `r(N_excluded)`,
  `r(N_stratum)`, `r(N_cell)`, `r(N_notpicked)`, `r(n_outliers)`,
  `r(kth_dist)`, `r(median_dist)`, `r(pathweight)`, `r(covariance)`,
  `r(path)`, `r(prune_rules)`, `r(prune_text)`, `r(checks)`,
  `r(checks_text)`, `r(ledger)`, and the matrices `r(status)` and `r(prune)`.
- Fix: `id()` (with `time()`, in a panel) must now be unique only within the
  sample `if` and `in` select, so one period of a panel can be used with
  `if year == 2019`; before, any duplicate anywhere in the data stopped the
  command with r(459).
- Fix: the replay subcommands failed with r(111) when the call held a quoted
  argument containing parentheses, such as `saving("a (1).png")`.
- New tests `test04_v020.do` and `test05_pruning.do`.

## 0.1.3 — 2026-12-20

Wording.

- The balance table's third column is now labeled `sample` and its header
  reads `/ sample SD`. The column and the SD have always been computed over
  every unit in the estimation sample; the old label `pool` collided with
  the `pool:` line, which counts the candidates left after `strata()`,
  `if`/`in`, and `exclude()`. The `r(balance)` column is renamed from `pool`
  to `sample` to match.

## 0.1.2 — 2026-11-09

Fixes.

- `peerpick spec`, `placebo`, and `stability` no longer drop a documented
  abbreviation when they replay the last call. In 0.1.1 any prefix of two
  or more letters matched an option being replaced, so `gr(border)` (the
  help's abbreviation of `group()`) was stripped as if it were `graph`,
  and the replays after `method(pscore)` failed with r(198). Each option
  is now matched against its own minimum abbreviation.
- When `distance(mahalanobis)` falls back to the standardized Euclidean
  distance (no more candidates than factors), `r(distance)` now says
  `euclidean` and `r(note)`, shown in the output, says why. Before, the
  fallback was silent and `r(distance)` said `mahalanobis`.
- An empty candidate pool (for example, a dataset holding only the focal
  unit) now exits with error 2001 and a message instead of a Mata
  conformability error.
- The examples do-file and the test files now run from the flat folder
  that `net get peerpick` fills as well as from a repo clone. Before,
  they looked only in `../data` and stopped with r(601) after `net get`.
- Help: the last example saves to the current folder (it named a
  `build/` folder that need not exist), and the Lawson and Hanson
  reference renders its title in italics instead of showing raw braces.
- `tests/build_testdata.do` quotes its temporary file, so it runs when
  the temporary folder path has a space.
- New checks in `tests/test03_regressions.do`.

## 0.1.1 — 2026-11-09

Fixes.

- The `graph` option no longer empties the stored results. In 0.1.0
  `graph dot` cleared `r()` before it was returned, so `r(gap)`,
  `r(peers)`, `r(balance)`, and the rest were missing after any call with
  `graph`.
- `method(cem)` with `strata()` and no factors now keeps the whole
  stratum, as the help says, and ignores `k()`. In 0.1.0 it kept an
  arbitrary 10 units of the stratum, chosen by the sort order.
- Candidates tied at the same distance are now taken in order of the id
  in every method that keeps the k nearest, so results no longer depend on
  the sort order or the Stata version. Untied results are unchanged.
- String ids that contain spaces (county names, for example) now stay
  whole: `r(peers)` quotes each id, and `peerpick stability` and the
  Jaccard overlap in `peerpick spec` work on whole ids. In 0.1.0
  `stability` split such ids into words, excluded nothing, and reported
  perfect stability.
- New `tests/test03_regressions.do` covers each fix.

## 0.1.0 — 2026-10-20

First release.

- Ten methods behind one syntax: `knn` (Mahalanobis or standardized
  Euclidean, with strata, caliper, and factor weights), `cem`, `typology`,
  `pscore`, `predicted`, `cluster`, `entropy`, `list`, `trajectory`, and
  `synth`.
- Every call leaves `pp_peer`, `pp_w`, `pp_dist`, `pp_rank`, a balance table
  of standardized differences, and the outcome gap with a t interval on the
  effective number of comparison units.
- `peerpick spec`, `peerpick placebo`, and `peerpick stability` replay the
  last call to check the choice.
- Synthetic-control weights solved by Lawson-Hanson nonnegative least
  squares with a sum-to-one constraint; entropy balancing by Newton's method
  on the dual, reporting the remaining imbalance when the focal unit lies
  outside the convex hull.
- `simulator/peer_simulator.html`: an offline, single-file companion page
  for making the same three choices by hand (unit, question, method) and
  watching the group, the gap, the balance, and the sensitivity change.
  Template, data, fonts, and build script included.
- Test battery on real data: Texas counties (ACS 2019-23, PLACES 2023,
  RUCC 2023), the SAIPE county poverty panel 2005-2023, and FRED state
  unemployment, income, and population 2000-2024.
