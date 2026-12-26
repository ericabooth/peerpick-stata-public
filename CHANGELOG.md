# Changelog

## 0.3.1 (2026-12-26)

`peerpick` keeps the sort order of the data, the estimation results in memory, and,
when a call with `replace` stops, the earlier `pp_` variables. `r(gap_post)` and
`r(rmspe_post)` cover the periods in `post()`, `peerpick stability` and
`peerpick spec` keep the call's `exclude()` and `dropfactor()`, and a name shared by
several units stops with a message. The balance table is printed for `path()` and
`method(trajectory)` without factors.

## 0.3.0 (2026-12-24)

`peerpick compare` puts the peer groups of the other methods next to the
call's group in one table, and can list them by unit (`grid`), keep each
method's weights (`keep`), or save the matches to a file (`matches()`).
`peerpick peers` lists each peer beside the focal unit, and
`peerpick validate` reports how well each method's peers predict the outcomes of
the other units. The output adds the `spread` column (a fifth column in
`r(balance)`), the distance of a typical peer, the peers' names, and the
`not_closer` check.

## 0.2.1 (2026-12-21)

`caliper()` works in every method that keeps the `k()` nearest and stops with
error 198 in the others, and `method(trajectory)` with factors stops with error
416 when the focal unit is missing one of them. The `weights_unused` check says
when `weights()` has no effect on the call. Results can differ from 0.2.0 when
`caliper()` is used with `cem`, `typology`, `predicted`, or `trajectory`, and when
`weights()` is used with `peerpick stability` or `peerpick spec, dropone`.

## 0.2.0 (2026-12-20)

`prune()` drops units before picking, `pp_status` and `ledger()` record what
happened to every unit and why, and `check:` lines report problems with the
candidates, the factors, or the peers. `path()` and `pathweight()` match on the
factors and the pre-period outcome path together, and `method(trajectory)` can use
factors in its distance. `covariance()` sets which units the distance is scaled
on. Results can differ from 0.1.3 when `strata()`, `method(cem)`, or
`method(trajectory)` with factors is used; `covariance(pool)` gives the 0.1.3
scaling.

## 0.1.3 (2026-12-20)

The third column of the balance table and of `r(balance)` is named `sample`.

## 0.1.2 (2026-11-09)

`r(distance)` and `r(note)` say when the standardized Euclidean distance is used
in place of the Mahalanobis distance. The examples and tests run from the folder
that `net get peerpick` fills.

## 0.1.1 (2026-11-09)

Candidates tied at the same distance are taken in order of the id, `method(cem)`
with `strata()` and no factors keeps the whole stratum, and ids can contain
spaces. Results can differ from 0.1.0 in these three cases.

## 0.1.0 (2026-10-20)

First release: several methods behind one syntax, a balance table and an outcome gap
after every call, and `peerpick spec`, `peerpick placebo`, and
`peerpick stability` to check the choice. It comes with three example datasets
and an offline simulator.
