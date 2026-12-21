# peerpick

**Choose a comparison group for one unit, see how well it matches, and check how much the choice mattered.**

`peerpick` builds a comparison group (peers) for one focal unit, whatever the unit is: a county, a city, a school, a hospital, a firm, a region, a country. It works from any dataset with one row per candidate (or one row per candidate and period). Ten methods share one syntax, so the method can change while the rest of the do-file stays put: nearest neighbours by Mahalanobis or standardized Euclidean distance, coarsened cells, typology cells, propensity scores, predicted values, k-means clusters, entropy balancing, a hand-picked list, trajectory distance on a panel, and synthetic-control weights. Every call leaves a flag, a weight, a distance, a rank, a balance table of standardized differences, and the gap on an outcome (the focal unit's value minus the group's weighted mean) with an interval.

Every unit in the data also gets a status: peer, candidate not picked, outside the stratum, or pruned, with the reason (missing values, size, outliers, a flag you set, beyond the caliper). Pruning is reported by default and applied only when you ask (`prune()`). The counts are returned in `r()` for a table or a flow chart, and `ledger()` writes one row per unit with its status and reason for a dashboard or a reviewer.

Three subcommands replay the call with one thing varied at a time: `peerpick spec` (a specification curve over k, distance, factors, and strata), `peerpick placebo` (every unit as the focal in turn), and `peerpick stability` (leave one comparison unit out, drop one factor).

```stata
use tx_counties, clear
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) strata(metro) k(10) outcome(unins)
```

```
peerpick: knn comparison group for 48479 (fips5)
  within strata: metro
  factors: pov lpop hisp medage pct65 bach unemp
  pool: 85 candidate(s); selected: 10
  units: 254 units in scope; 1 pruned for missing values (unins 1); 167 outside the focal unit's stratum; 75 candidate(s) not picked; 10 peer(s)
  support: peer 10 is at distance  2.389; the median candidate is at  3.725
  check: 6 unit(s) in the sample are multivariate outliers on the factors (Hadi test, p = .05); kept: add prune(outliers) to drop them
  check: the focal unit lies outside every candidate's range on: hisp (any comparison on these extrapolates)

  balance on the factors (std diff = (peer mean - focal) / sample SD)
  ----------------------------------------------------------------
  factor                    focal      peers     sample  std diff
  ----------------------------------------------------------------
  pov                          21       18.8       14.9     -0.34
  lpop                       12.5       12.4        9.9     -0.06
  hisp                       95.1       71.1       35.4     -1.06
  medage                     29.8       33.9       39.9      0.64
  pct65                        10       13.5       18.8      0.59
  bach                       20.9       20.6       21.5     -0.04
  unemp                       5.5       5.69       4.65      0.08
  ----------------------------------------------------------------

  outcome unins: focal =    36.2, peers =      29, gap =    7.16  [95% CI   2.72,   11.6]
```

Then:

```stata
peerpick spec, k(5 10 15) distance(all) dropone nostrata graph
peerpick placebo, graph
peerpick stability
```

## Pruning, status, and the ledger

Units are dropped only when you ask, and the output says what happened to each:

```stata
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) strata(metro) k(10) outcome(unins) ///
    prune(size(pop 10000) outliers) ledger(webb_ledger.csv, replace) replace
```

```
  pruning rules: size(pop 10000) outliers
  units: 254 units in scope; 1 pruned for missing values (unins 1); 92 pruned for size (pop < 10000); 4 pruned as outliers (Hadi, p = .05); 84 outside the focal unit's stratum; 62 candidate(s) not picked; 10 peer(s)
  check: the focal unit lies outside every candidate's range on: hisp medage (any comparison on these extrapolates)
  ledger written to webb_ledger.csv
```

| Rule | Default | What it does |
|---|---|---|
| missing values | always | drops units missing a factor, the outcome, a stratum, or part of the path; counts by variable; error 416 if the focal unit is missing one |
| `prune(size(var #))` | off | drops units with `var` below `#` (the unit mean, in a panel) |
| `prune(flag(var))` | off | drops units where `var` is nonzero: own policy change, known data problem |
| `prune(outliers[(p)])` | flagged, kept | multivariate outlier test on the factors, in Mata: Hadi's test (the `hadimvo` algorithm, same results) up to 5,000 units, BACON above that; drops the flagged units when asked |
| `caliper(#)` | off | candidates beyond the distance get their own status, and the note gives the nearest candidate's distance; works in every method that keeps the k nearest, on that method's distance |
| checks | on | `range`, `support`, `shortfall`, `sparse` (`mincell()`), `outliers`, `focal_outlier`, `outlier_skipped`, `focal_size`, `focal_flag`, `collinear`, `fallback`, `weights`, `weights_unused`, `noconverge`: reported, never applied |

The focal unit is never pruned; when it meets a rule, a check line says so. `pp_status` holds codes 1 to 11 with a value label; `r(status)` (11 x 1) and `r(prune)` (5 x 1) hold the counts with row names; `r(prune_text)` is the `units:` line; `r(checks)` and `r(checks_text)` hold the checks. The ledger has one row per unit: id, name, status code and text, reason, rank, distance, weight, outlier flag and outlier-test distance, the factors, and the settings of the call.

## Why

Saying how a unit is doing means comparing it with a group, and three choices go into that group: the **pool** (who is a candidate at all), the **factors** (what "similar" is measured on), and the **method** (how similarity becomes a group). Report authors tend to state the first and bury the other two. `peerpick` keeps them separate, prints the balance so the resemblance is visible, and makes the sensitivity checks one line each, so a gap that depends on one factor or one comparison unit is caught before it is published.

## Install

```stata
net install peerpick, from("https://raw.githubusercontent.com/ericabooth/peerpick-stata-public/main/") replace
net get peerpick, from("https://raw.githubusercontent.com/ericabooth/peerpick-stata-public/main/")
help peerpick
```

`net get` fetches the three example datasets, the examples do-file, and the test battery into the current folder; `do peerpick_examples.do` and the test files run from there as they are. From a local copy of this folder, `net install peerpick, from("/path/to/peerpick")` does the same. Base Stata and Mata, no dependencies; Stata 16 or later.

## Methods

| `method()` | Group | Needs |
|---|---|---|
| `knn` (default) | the k nearest on the factors, the outcome path, or both; Mahalanobis or standardized Euclidean, optional strata and caliper | factors, `path()`, or both |
| `cem` | the focal unit's cell after cutting each factor into quantile bins, then the k nearest inside it (with strata and no factors, the whole stratum) | factors or strata |
| `typology` | every unit in the focal unit's stratum | `strata()` |
| `pscore` | the k units in group 0 nearest the focal unit on a propensity score (the fitted probability of group membership from a logit) | factors, `group()` |
| `predicted` | the k units whose fitted outcome is nearest the focal unit's fitted outcome | factors, `outcome()` |
| `cluster` | every other member of the focal unit's k-means cluster | factors |
| `entropy` | weights on every candidate so the weighted factor means equal the focal values | factors |
| `list` | a group given by hand, with the same balance table and checks | `peers()` |
| `trajectory` | the k units whose outcome path over a window is nearest, in levels or growth | `time()`, `outcome()`, `pre()` |
| `synth` | nonnegative donor weights summing to one, fitted to the pre-window outcome path | `time()`, `outcome()`, `pre()` |

The help file describes each one, what it is for, and what it returns.
Candidates tied at the same distance are taken in order of the id, so the
group does not depend on the sort order. When a string id contains spaces,
`r(peers)` lists each id in double quotes.

## Formulas

For a focal unit $f$ and a candidate $j$ with factor vectors $\mathbf{x}$,
the default distance is Mahalanobis, using the covariance matrix
$\mathbf{S}$ of the factors over every unit left after `if`/`in`, missing
values, and pruning (`covariance(sample)`, the default), so the scale does
not shrink when `strata()` leaves a small pool. `covariance(pool)` computes
$\mathbf{S}$ over the candidates and the focal unit only, as 0.1.x did:

$$d_j = \sqrt{(\mathbf{x}_j - \mathbf{x}_f)^{\top} \mathbf{S}^{-1} (\mathbf{x}_j - \mathbf{x}_f)}$$

With `distance(euclidean)`, or when the units that set $\mathbf{S}$ do not
outnumber the factors by at least two, each factor $m$ is divided by its standard deviation $\sigma_m$
over the same units, and `weights()` gives the factor
weights $v_m$ (all 1 by default):

$$d_j = \sqrt{\sum_m v_m \left(\frac{x_{jm} - x_{fm}}{\sigma_m}\right)^2}$$

With `path()` (wide pre-period outcome columns) or `method(trajectory)`
with factors, the factor distance $d^{x}_j$ and the path distance $d^{y}_j$
(Euclidean on the path columns, each divided by its SD) are combined with
the weight $\lambda$ from `pathweight()`:

$$d_j = \sqrt{(d^{x}_j)^2 + \lambda \, (d^{y}_j)^2}$$

The balance table's standardized difference for factor $m$ is
$(\bar{x}^{\text{peer}}_m - x_{fm}) / s_m$, where $\bar{x}^{\text{peer}}_m$
is the weighted peer mean and $s_m$ is the standard deviation over every
unit in the estimation sample (`strata()` limits who can be a peer but does
not change this scale).

With comparison weights $w_j$ that sum to one over the group (equal weights
for the k-nearest methods), the gap in the outcome $y$ and its interval are

$$G = y_f - \sum_j w_j y_j, \qquad G \pm t_{n_{\text{eff}} - 1} \, \frac{s_w}{\sqrt{n_{\text{eff}}}}, \qquad n_{\text{eff}} = \frac{\left(\sum_j w_j\right)^2}{\sum_j w_j^2}$$

where $s_w$ is the weighted standard deviation of the peers' outcomes. The
interval describes the spread of the comparison group; it is not a test of
a policy effect.

The checks use three more quantities:

- `peerpick spec` and `peerpick stability` report the overlap of a group
  $A$ with the base group $B$ as the Jaccard index $|A \cap B| / |A \cup B|$,
  which is 1 for the same list and 0 for no shared units.
- `peerpick placebo` makes each unit in the sample the focal unit in turn.
  With $N$ the number of units that find a comparison group (the others are
  skipped and counted in `r(n_failed)`), it reports
  $r(\text{share\_ge}) = \frac{1}{N} \sum_i \mathbf{1}\{|G_i| \ge |G_f|\}$,
  the share of gaps at least as large as the focal unit's in absolute value,
  counting the focal unit itself.
- `method(synth)` chooses donor weights $w_j \ge 0$ with $\sum_j w_j = 1$
  to minimize $\sum_t \left(y_{ft} - \sum_j w_j y_{jt}\right)^2$ over the
  `pre()` window, and `method(entropy)` chooses weights as close to uniform
  as possible (minimum $\sum_j w_j \ln(N w_j)$) such that
  $\sum_j w_j \mathbf{x}_j = \mathbf{x}_f$.

## Outlier tests

`prune(outliers[(p)])` and the default `outliers` check use a multivariate
outlier test on the $k$ factors (and path columns) of the $N$ units left after
missing values and the size and flag rules, at level $p$ (default .05). Both tests run in Mata and leave the
random-number state alone. Which one ran is in `r(outlier_test)`, the
`check:` and `units:` lines, and the ledger.

| Units tested | Test | Matches |
|---|---|---|
| 5,000 or fewer | Hadi (1992, 1994) | Stata's `hadimvo` 1.3.1: same flags and distances |
| more than 5,000 | BACON (Billor, Hadi, and Velleman 2000) | `mvBACON` in the R package robustX 1.2.8, `init.sel = "dUniMedian"`: same flags |

Both tests build a *clean subset* of units, estimate the mean
$\bar{\mathbf{x}}_S$ and covariance $\mathbf{S}_S$ (divisor $r-1$) from its $r$
members, and measure every unit's squared Mahalanobis distance from it,

$$D^2_i = (\mathbf{x}_i - \bar{\mathbf{x}}_S)^{\top} \mathbf{S}_S^{-1} (\mathbf{x}_i - \bar{\mathbf{x}}_S).$$

Both start from the units nearest the coordinatewise medians, which keeps a
cluster of outliers from pulling the starting point. Constant and collinear
factors are dropped first; with $N \le 3k+1$ units, or when the factors have
no usable variation, the test does not run and the check `outlier_skipped`
says why. In both, $h = (N+k+1)/2$.

**Hadi.** Order the units by distance from the medians, re-center on the
mean of the first $\lfloor h \rfloor$, and take the $r = k+1$ nearest as the
subset (adding units while it is singular). Grow it one unit at a time: at
each size, recompute $D^2_i$ for every unit and keep the $r+1$ smallest, until
$r = \lfloor h \rfloor$. Then, with

$$c_{N,k} = \left(1 + \frac{2}{N-1-3k} + \frac{k+1}{N-k}\right)^2, \qquad \chi^2_{\text{crit}} = \chi^2_{k}\left(1 - \frac{p}{N}\right),$$

where $\chi^2_k(q)$ is the $q$ quantile of the chi-squared distribution with
$k$ degrees of freedom, keep adding the next-nearest unit while its
$D^2/c_{N,k}$ is below $\chi^2_{\text{crit}}$. A unit is an outlier when
$D^2_i / c_{N,k} \ge \chi^2_{\text{crit}}$, and the reported distance is
$\sqrt{D^2_i / c_{N,k}}$. Re-sorting every unit at every size makes the time
grow with the square of $N$ (about 5 seconds at 5,000 units).

**BACON.** Start from the $m = \min(4k, N/2)$ units nearest the medians
(more if that subset is singular). Then repeat: estimate the subset's mean
and covariance, compute $d_i = \sqrt{D^2_i}$ for every unit, and make the new
subset the units with

$$d_i < c_{Nkr} \sqrt{\chi^2_{k}\left(1 - \frac{p}{N}\right)}, \qquad c_{Nkr} = 1 + \frac{k+1}{N-k} + \frac{2}{N-1-3k} + \max\left(0, \frac{h-r}{h+r}\right),$$

until the subset stops changing (at most 100 rounds; usually under 15). Units
outside the final subset are outliers, and the reported distance is $d_i$.
A full `peerpick` call takes 0.3 seconds at 50,000 units and 1.6 seconds at
200,000.

**How the two were tested.** The Mata Hadi test was compared with `hadimvo`
on 14 data sets (auto, the Texas counties, Grunfeld, simulated data from 60
to 3,000 units with shifted and skewed values, a collinear set, and a set too
small to test): every flag matched and every distance agreed to within
$3 \times 10^{-7}$, and both refused the one set too small to test. The Mata BACON was
compared with `mvBACON` on 11 data sets up to 50,000 units: every flag
matched, and distances agreed to within $3 \times 10^{-6}$ (the precision of
the exported file). On 13 data sets small enough for both, BACON and Hadi
flagged the same units in 12; on Grunfeld, Hadi flagged 64 firm-years and
BACON 60, all among Hadi's 64. `peerpick_test05_pruning.do` checks a
5,200-unit set against the count `mvBACON` gives (28) and checks that the
random-number state is unchanged after a call.

**Why `mvBACON` and not Weber's `bacon`.** The Stata `bacon` command (Weber
2010, *Stata Journal* 10: 331-338), version 1.0.1, departs from the BACON
algorithm in ways that change which units it flags, so it could not serve as
the reference:

- It compares the *unsquared* distance $d_i$ with $c \cdot \chi^2_{k}(1-\alpha)$,
  the chi-square quantile itself rather than its square root, which makes
  the cutoff far too lenient: on `auto` (mpg, price, weight) it flags 0 cars,
  where `mvBACON`, peerpick, and `hadimvo` each flag the same 14.
- Its quantile uses $1-\alpha$ (default $\alpha = .15$) rather than $1 - \alpha/N$.
- A unit, once in the clean subset, never leaves it; in the algorithm the
  subset is redrawn from all units at every round.
- Its correction factor uses $1/(N-h-k)$ where `mvBACON` uses $2/(N-1-3k)$.

`mvBACON` (Maechler and coauthors, robustX on CRAN) follows the published
steps, so peerpick matches it.

## The simulator

[Open the simulator](https://ericabooth.github.io/peerpick-stata-public/simulator/peer_simulator.html) to make the same three choices by hand and watch the result. Pick a unit type, a question, and a method; then move the settings (focal unit, factors, k, strata, caliper, and the method's own options) and see the comparison group, the gap, the balance, and the sensitivity change, with notes and references that follow the settings. Each chart has a "How to read" button, and "Pin this setup" builds a comparison table across setups. Counties use the real data in this package; the other unit types are simulated for teaching. Deep links such as `#county/benchmark/knn` open a scenario directly.

The page is one file, `simulator/peer_simulator.html`, with the fonts, the data, and all code inline. It runs offline from any folder, so it can be copied to a shared drive or opened from `net get peerpick`. `simulator/build_simulator.py` rebuilds it from the template and `county_data.csv`.

## Example data

Three real datasets ship with the package so the examples and the tests run as written:

- `tx_counties.dta`: 254 Texas counties. Uninsured adults 18-64 from CDC PLACES (2025 release, 2023 data), poverty, population, share Hispanic, median age, share 65+, bachelor's share, and unemployment from the ACS 2019-23 five-year estimates, and the 2023 USDA rural-urban continuum code with metro and border flags.
- `tx_county_panel.dta`: the SAIPE poverty rate and median household income for Texas counties, 2005-2023.
- `us_states.dta`: annual unemployment (BLS), per capita personal income (BEA), and population (Census) for the 50 states and DC, 2000-2024, via FRED.

`tests/build_testdata.do` rebuilds them from the raw downloads.

## Related commands

- **One treated unit and a policy to evaluate:** to find a donor pool of similar units ("policy twins") for a before/after design, use `strata()` and `caliper()` to limit the candidates, `path()` or `method(trajectory)` to match on the outcome before the policy, and `ledger()` to save the list. Then give the peers to `synth`, `scpi`, or `sdid` for weights and intervals, or to `didregress`, `csdid`, or `did_multiplegt` for difference-in-differences. `peerpick` picks and checks the group; it does not estimate the policy's effect. [`peermatch`](https://github.com/ericabooth/peermatch-stata-public) is kept so that older do-files still run. Since version 0.3.0 it calls `peerpick` and prints the equivalent call.
- **Many treated units, with estimation:** official `teffects nnmatch` and `teffects psmatch`, `psmatch2`, and `kmatch`, with `tebalance` or `pstest` for balance. `cem` and `ebalance` are the full versions of the coarsened-cell and entropy methods offered here for one focal unit.

## Tests

```stata
cd tests
do peerpick_runall.do
```

`peerpick_test01_methods.do` runs every method on the county cross-section and checks the results against hand computations (distances, fitted values, cell membership, weight sums, convex-hull behaviour of the entropy weights, error codes). `peerpick_test02_panel_subcommands.do` does the same for the two panel methods (the trajectory distance by hand, the synthetic-control fit against equal weights and the best single donor) and for the three subcommands. `peerpick_test03_regressions.do` checks the fixes in 0.1.1 (stored results with `graph`, `cem` on strata alone, tie-breaking by id, and string ids with spaces) and 0.1.2 (option abbreviations in the replays, the reported Mahalanobis fallback, and the empty-pool error). `peerpick_test04_v020.do` checks what 0.2.0 added against hand computations: the sample and pool covariance, `path()` and `pathweight()`, trajectory with factors (equal to `knn` with `path()` on the same data), the support numbers, constant and collinear factors, shortfall, and the stability rows for a path. `peerpick_test05_pruning.do` checks every pruning rule and check against counts made by hand, the status codes, the counts in `r()`, and the ledger files (`.dta` and `.csv`). `peerpick_test06_v021.do` checks what 0.2.1 changed: `caliper()` in every method against distances computed by hand, the errors in the methods that do not use it, the `weights_unused` check, a ledger file that is the same on every run, `weights()` in the drop-one-factor runs, `if` with the panel methods, and the runs of the specification curve. Each file stops at the first failing `assert`. The battery passes on Stata 16.1 and 19.5, with `varabbrev` on and off.

## Files

```
peerpick/
  src/peerpick.ado        the command, its helpers, and the Mata routines
  src/peerpick.sthlp      help
  data/                   example datasets
  examples/               the help-file examples as a do-file
  simulator/              the in-browser simulator (built page, template, data, build script)
  tests/                  test battery and the data builder
  peerpick.pkg, stata.toc package files for net install
  CHANGELOG.md, LICENSE
```

## Companion book

`peerpick` is used in Chapter 8 and Appendix E of:

Booth, E. A., and E. Teas. January 2027. *Applied Program Evaluation Using Stata:
A Practical Workflow from Data to Deliverables*. Austin, TX: Applied Evidence Press.
<https://ericabooth.github.io/applied-evaluation-stata/>

## Author

Eric A. Booth, Sr Researcher, Texas 2036 (eric.a.booth@gmail.com).

## License

MIT. See `LICENSE`.
