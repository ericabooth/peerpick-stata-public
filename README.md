# peerpick

`peerpick` is a Stata command that chooses a comparison group. You name the unit you are studying (the focal unit) and the characteristics to match on (the factors), and it finds the units in your data that are most like the focal unit. The units can be counties, cities, schools, hospitals, firms, regions, or countries. The data need one row per candidate, or one row per candidate and period.

This call finds ten Texas metro counties similar to Webb County on poverty, population, percent Hispanic, median age, percent 65 and older, bachelor's degrees, and unemployment. It then compares uninsured rates: 36.2 percent of adults 18-64 in Webb County, against an average of 29 percent in the ten peers.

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
  peers: El Paso County; Cameron County; Hidalgo County; Maverick County;
   Nueces County; Atascosa County; Ector County; Bexar County; San Patricio
   County; Victoria County
  support: peer 10 is at distance  2.389; the median candidate is at  3.725
  check: 6 unit(s) in the sample are multivariate outliers on the factors (Hadi test, p = .05); kept: add prune(outliers) to drop them
  check: the focal unit lies outside every candidate's range on: hisp (any comparison on these extrapolates)

  balance on the factors (std diff = (peer mean - focal) / sample SD;
  spread = SD of the factor among the peers / sample SD)
  ------------------------------------------------------------------------
  factor                    focal      peers     sample  std diff  spread
  ------------------------------------------------------------------------
  pov                          21       18.8       14.9     -0.34    0.66
  lpop                       12.5       12.4        9.9     -0.06    0.71
  hisp                       95.1       71.1       35.4     -1.06    0.71
  medage                     29.8       33.9       39.9      0.64    0.41
  pct65                        10       13.5       18.8      0.59    0.34
  bach                       20.9       20.6       21.5     -0.04    0.56
  unemp                       5.5       5.69       4.65      0.08    0.46
  ------------------------------------------------------------------------
  distance from the focal unit, in SD per factor: peers' mean 0.54,
  typical peer 0.78, typical candidate 1.58

  outcome unins: focal =    36.2, peers =      29, gap =    7.16  [95% CI   2.72,   11.6]
```

The call adds variables to your data that flag the peers and give their weights and ranks, along with the distance from the focal unit for every eligible candidate. The balance table gives the standardized difference on each factor and the spread among the peers. The gap is the focal unit's value minus the weighted mean of the group, and it is reported with an interval when you name an outcome.

The default method takes the nearest neighbors by Mahalanobis distance. You can use standardized Euclidean distance instead, or switch with `method()` to coarsened cells, typology cells, propensity scores, predicted values, k-means clusters, entropy balancing, a hand-picked list, trajectory distance on a panel, or synthetic-control weights. The methods share one syntax, so you can change the method and leave the rest of your do-file as it is. [Methods](#methods) lists what each one needs.

To see how much the result depends on those choices, use the subcommands that rerun your last call with one thing changed at a time. `peerpick spec` draws a specification curve over k, distance, factors, and strata. `peerpick placebo` makes each unit the focal unit in turn. `peerpick stability` leaves out one comparison unit, or one factor, at a time.

```stata
peerpick spec, k(5 10 15) distance(all) dropone nostrata graph
peerpick placebo, graph
peerpick stability
```

## Comparing methods

`peerpick compare` runs the methods that your call has enough information for and puts the resulting groups in one table. You can add a group you already use, such as last year's peer list. For each group, the table shows how close the peers' mean is to the focal unit, how close a typical peer is, which factor fits worst, and how far the group overlaps with the one from your call. You do not need an outcome to run it, so you can settle on a group before you see the gap.

```stata
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) strata(metro) k(10) replace
peerpick compare, group(border) grid
```

```
peerpick compare: 5 comparison group(s) for 48479 (fips5), 4 distinct
  factors: pov lpop hisp medage pct65 bach unemp
  -------------------------------------------------------------------
                             distance in SD   largest std diff
  group               peers   mean  typical   factor   size  overlap
  -------------------------------------------------------------------
  knn (this call)        10   0.52     0.76   hisp      -1.06    1.00
  euclidean              10   0.52     0.76   hisp      -1.06    1.00
  cem, 2 bins             4   0.50     0.74   hisp      -1.10    0.27
  pscore                 10   1.60     1.74*  hisp      -2.63    0.11
  cluster                 6   0.35     0.58   hisp      -0.64    0.60
  -------------------------------------------------------------------
  all candidates         85   1.31     1.56   hisp      -2.74    0.12
  -------------------------------------------------------------------
  mean: distance from the focal unit to the peers' weighted mean, per factor
  typical: distance to a typical peer (root mean square over the peers)
  overlap: Jaccard index with the group from this call
  * a typical peer is no closer to the focal unit than a typical candidate
  no group from entropy: no weights reproduce the focal unit's factor values
  not run: predicted needs prior(), an earlier outcome; path, growth, both,
   synth need path()
  picked by at least 3 of 5 method runs: Cameron County (4); Ector County
   (4); Hidalgo County (4); Nueces County (4); Bexar County (3); El Paso
   County (3); Maverick County (3)
  runs that picked each unit are counted in pp_votes

  who picked whom: x = peer; a number is the weight where weights differ
  -----------------------------------------------------------------------
  unit                 dist  runs    call  euclid     cem  pscore cluster
  -----------------------------------------------------------------------
  Cameron County       0.36     4       x       x       x               x
  Hidalgo County       0.56     4       x       x       x               x
  Ector County         0.68     4       x       x       x               x
  Nueces County        0.78     4       x       x               x       x
  El Paso County       0.48     3       x       x                       x
  Maverick County      0.53     3       x       x                       x
  Bexar County         0.99     3       x       x               x
  Atascosa County      0.87     2       x       x
  San Patricio Cou~y   0.97     2       x       x
  Victoria County      1.04     2       x       x
  Liberty County       1.14     1                       x
  Harris County        1.26     1                               x
  Hays County          1.44     1                               x
  Comal County         1.91     1                               x
  Williamson County    1.93     1                               x
  Fort Bend County     1.95     1                               x
  Travis County        1.98     1                               x
  Kendall County       2.19     1                               x
  Collin County        2.23     1                               x
  -----------------------------------------------------------------------
  dist: distance of the unit from the focal unit, SD per factor
```

In this example, the ten counties with propensity scores closest to Webb County's are, taken together, farther from it on the seven factors than a typical metro county is (1.74 against 1.56). The first row differs slightly from the output above because this call names no outcome, so Loving County, which has no uninsured rate, stays in the sample. The propensity score answers a different question: which counties off the border look most like border counties. Two counties with equal scores can still differ on each factor. In the grid, eight of the ten counties it picks are not picked by any other method.

- All groups are measured on the same factors, standard deviations, and candidates, whatever method formed them.
- `with(oldlist)` adds a group you already have: a 0/1 marker or a weight variable.
- `path()` in the `peerpick` call adds the methods that use earlier outcomes, and `prior()` gives `predicted` an earlier outcome to predict.
- A method that finds no group is listed with the reason.
- `balance` prints the standardized differences by factor and group; `r(compare)`, `r(stddiff)`, and `r(common)` hold the results, and `pp_votes` counts the runs that picked each unit.
- The table does not name a best method. Choose the one that fits your question, then add `outcome()`.
- The methods start from the same candidates, except that the propensity score takes its peers only from outside the group in `group()`.

## Listing and saving the matches

```stata
peerpick peers, mutual
```

```
peerpick peers: 10 comparison unit(s) for 48479 (fips5), method knn
  ----------------------------------------------------------------
  unit                    rank   weight     dist   farthest   size
  ----------------------------------------------------------------
  Webb County            focal
  Cameron County             1    0.100     0.36   pct65      0.57
  El Paso County             2    0.100     0.48   lpop       0.65
  Hidalgo County             3    0.100     0.56   pov        0.97
  Maverick County            4    0.100     0.53   lpop      -0.85
  Nueces County              5    0.100     0.78   hisp      -1.45
  Atascosa County            6    0.100     0.87   hisp      -1.34
  Ector County               7    0.100     0.68   hisp      -1.44
  Bexar County               8    0.100     0.99   hisp      -1.57
  San Patricio County        9    0.100     0.97   hisp      -1.72
  Victoria County           10    0.100     1.04   hisp      -2.09
  ----------------------------------------------------------------
  mutual: 6 of the 10 would pick the focal unit in turn: Cameron County; El
   Paso County; Hidalgo County; Maverick County; Nueces County; Bexar County
  dist: distance from the focal unit, SD per factor; farthest: the factor on
  which the peer differs most, with (peer - focal) / SD as its size;
  rank: by the method's own distance, or by weight when weights differ
```

| To get | Use |
|---|---|
| the peers, with their distances, the factor on which each differs most, and the outcome | `peerpick peers`; `values` adds every factor; `mutual` shows which peers would pick the focal unit in turn |
| a grid of units by methods in the Results window | `peerpick compare, grid` |
| the weights from each method as variables (`pp_w_euclidean`, `pp_w_cem`, ...) | `peerpick compare, keep` |
| one row per method and peer in a `.dta` or `.csv` file, with weights, distances, gaps, and factor values | `peerpick compare, matches(filename, replace)` |
| every unit, picked or not, with its status and the reason | `ledger(filename, replace)` in the `peerpick` call |

## Do the peers predict the outcome?

```stata
peerpick validate, outcome(unins) k(5 10) group(border)
```

```
peerpick validate: 85 units, 5 method(s) .................

  how well do the peers' means predict unins? Each candidate is the focal
   unit in turn. 48479 takes no part, so its own value is not used.
  ------------------------------------------------------------------
  method                k   units       error   relative      near
  ------------------------------------------------------------------
  knn                   5      85       3.423       0.53      0.43
  knn                  10      85        3.87       0.60      0.54
  euclidean             5      85        2.41       0.37      0.33
  euclidean            10      85       3.016       0.46      0.44
  cem                   5      62       4.043       0.57      0.66
  cem                  10      62       4.043       0.57      0.66
  pscore                5      85       6.774       1.04      1.15
  pscore               10      85       6.685       1.03      1.12
  cluster                      85       4.279       0.66      0.64
  ------------------------------------------------------------------
  all candidates               85        6.49       1.00      1.00
  ------------------------------------------------------------------
  error: root mean square of (unit - its peers' mean), in units of unins
  relative: that error over the error of the mean of all candidates, for the
   same units; below 1 means the peers predict better than the overall mean
  near: relative, for the 22 units nearest to 48479
  not checked: predicted: needs prior(), an earlier outcome; path: needs
   path(); growth: needs two or more path() columns; both: needs path();
   synth: needs two or more path() columns
```

`peerpick validate` makes each of the other metro counties the focal unit in turn, picks its peers by each method, and compares the peers' mean with that county's own rate. Webb County is left out, so its rate cannot influence your choice of a method or of `k()`. In this example, the nearest neighbors predict a county's rate with 0.4 to 0.6 times the error of the overall mean, and the propensity-score peers do no better than the overall mean. The uninsured rate in this file is a model-based estimate (CDC PLACES) built partly from the same kind of factors, so methods that match on those factors look better here than they would on an independent outcome. A low error means that the group is a good benchmark for this outcome. It does not make the group the right counterfactual for a policy.

A group's mean can be close to the focal unit even when its members are not. One county that is much richer than the focal unit and one that is much poorer average to a close match. Check the `spread` column in the balance table, which gives the SD of each factor among the peers. For each factor, the squared standardized difference plus the squared spread is the mean squared distance of the peers from the focal unit, so you can work out how much of the closeness comes from averaging. The `not_closer` check warns when a typical peer is no closer than a typical candidate.

## Pruning, status, and the ledger

`peerpick` gives each unit in the data a status: peer, candidate not picked, outside the stratum, or pruned, with the reason (missing values, size, outliers, a flag you set, or beyond the caliper). By default it drops only units with missing values and reports the units that the other rules would affect. Use `prune()` to apply those rules, and `ledger()` to write a file with one row per unit, its status, and the reason, which you can give to a reviewer or load in a dashboard. The counts are also returned in `r()` for a table or a flow chart.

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
| checks | on | `range`, `support` (not for `cem`), `not_closer`, `shortfall`, `sparse` (`mincell()`), `outliers`, `focal_outlier`, `outlier_skipped`, `focal_size`, `focal_flag`, `collinear`, `fallback`, `weights`, `weights_unused`, `noconverge`: reported, never applied |

The focal unit is never pruned; when it meets a rule, a check line says so. `pp_status` holds codes 1 to 11 with a value label; `r(status)` (11 x 1) and `r(prune)` (5 x 1) hold the counts with row names; `r(prune_text)` is the `units:` line; `r(checks)` and `r(checks_text)` hold the checks. The ledger has one row per unit: id, name, status code and text, reason, rank, distance, weight, outlier flag and outlier-test distance, the factors, and the settings of the call.

## Choosing the pool, the factors, and the method

To form a comparison group, you choose the **pool** (who is a candidate), the **factors** (what "similar" is measured on), and the **method** (how similarity becomes a group). Sometimes a law, a program rule, or the study design makes these choices for you. When it does not, they depend on the question, the unit and its level (50 states or thousands of schools), the design (whether earlier outcomes should be matched), and the outcome (which factors drive it).

More than one method can still be reasonable after that, and a reader will want to know why you chose yours. Report how close the group is, compare it with the groups from other methods, and run the sensitivity checks before you publish, so that you know whether the gap depends on one factor or one comparison unit. The help file has a section on choosing (`help peerpick`, "When nothing names the comparison group").

## Install

```stata
net install peerpick, from("https://raw.githubusercontent.com/ericabooth/peerpick-stata-public/main/") replace
net get peerpick, from("https://raw.githubusercontent.com/ericabooth/peerpick-stata-public/main/")
help peerpick
```

`net get` copies the example datasets, the examples do-file, and the test files into the current folder, and you can run `do peerpick_examples.do` and the tests from there. To install from a local copy of this folder, use `net install peerpick, from("/path/to/peerpick")`. `peerpick` needs Stata 16 or later and no other packages.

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

The help file describes what each method is for and what it returns.
Candidates tied at the same distance are taken in order of the id, so the
group does not depend on the sort order. When a string id contains spaces,
`r(peers)` lists each id in double quotes.

## Formulas

For a focal unit $f$ and a candidate $j$ with factor vectors $\mathbf{x}$,
the default distance is Mahalanobis, using the covariance matrix
$\mathbf{S}$ of the factors over every unit left after `if`/`in`, missing
values, and pruning (`covariance(sample)`, the default), so the scale does
not shrink when `strata()` leaves a small pool. `covariance(pool)` computes
$\mathbf{S}$ over the candidates and the focal unit only:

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
not change this scale). The spread is the weighted (population) SD of the
factor among the peers on the same scale. Together they give the mean squared
distance of the peers from the focal unit on that factor:

$$\sum_j w_j \left(\frac{x_{jm} - x_{fm}}{s_m}\right)^2 = \left(\frac{\bar{x}^{\text{peer}}_m - x_{fm}}{s_m}\right)^2 + \sum_j w_j \left(\frac{x_{jm} - \bar{x}^{\text{peer}}_m}{s_m}\right)^2$$

The distance of a typical peer is the square root of the left side averaged
over the factors; the distance of the peers' mean uses the first term on the
right only; and a typical candidate is the left side with every candidate
equally weighted.

With comparison weights $w_j$ that sum to one over the group (equal weights
for the k-nearest methods), the gap in the outcome $y$ and its interval are

$$G = y_f - \sum_j w_j y_j, \qquad G \pm t_{n_{\text{eff}} - 1} \, \frac{s_w}{\sqrt{n_{\text{eff}}}}, \qquad n_{\text{eff}} = \frac{\left(\sum_j w_j\right)^2}{\sum_j w_j^2}$$

where $s_w$ is the weighted standard deviation of the peers' outcomes. The
interval describes the spread of the comparison group; it is not a test of
a policy effect.

The checks use these quantities:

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
missing values and the size and flag rules, at level $p$ (default .05). Both tests run in Mata and do not
change the random-number state. Which one ran is in `r(outlier_test)`, the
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

**Difference from Weber's `bacon`.** The reference is `mvBACON` because the Stata
`bacon` command (Weber 2010, *Stata Journal* 10: 331-338), version 1.0.1, departs
from the BACON algorithm in ways that change which units it flags:

- It compares the *unsquared* distance $d_i$ with $c \cdot \chi^2_{k}(1-\alpha)$,
  the chi-square quantile itself rather than its square root. The cutoff is
  much higher as a result: on `auto` (mpg, price, weight) it flags 0 cars,
  where `mvBACON`, peerpick, and `hadimvo` each flag the same 14.
- Its quantile uses $1-\alpha$ (default $\alpha = .15$) rather than $1 - \alpha/N$.
- A unit, once in the clean subset, never leaves it; in the algorithm the
  subset is redrawn from all units at every round.
- Its correction factor uses $1/(N-h-k)$ where `mvBACON` uses $2/(N-1-3k)$.

`mvBACON` (Maechler and coauthors, robustX on CRAN) follows the published
steps, so peerpick matches it.

## The simulator

The [simulator](https://ericabooth.github.io/peerpick-stata-public/simulator/peer_simulator.html) is a web page where you can try these choices without Stata. Pick a unit type, a question, and a method, then change the settings (focal unit, factors, k, strata, caliper, and the method's own options). The comparison group, the gap, the balance, and the sensitivity checks update, along with notes and references for the settings you chose. Each chart has a "How to read" button, and "Pin this setup" builds a comparison table across setups. Counties use the real data in this package; the other unit types are simulated for teaching. A link that ends in, for example, `#county/benchmark/knn` opens that scenario directly.

The page is one file, `simulator/peer_simulator.html`, with the fonts, the data, and the code inside it. It works offline, so you can copy it to a shared drive or open the copy that `net get peerpick` downloads. `simulator/build_simulator.py` rebuilds it from the template and `county_data.csv`.

## Example data

The examples and tests use these datasets, which come with the package:

- `tx_counties.dta`: 254 Texas counties. Uninsured adults 18-64 from CDC PLACES (2025 release, 2023 data), poverty, population, share Hispanic, median age, share 65+, bachelor's share, and unemployment from the ACS 2019-23 five-year estimates, and the 2023 USDA rural-urban continuum code with metro and border flags.
- `tx_county_panel.dta`: the SAIPE poverty rate and median household income for Texas counties, 2005-2023.
- `us_states.dta`: annual unemployment (BLS), per capita personal income (BEA), and population (Census) for the 50 states and DC, via FRED: 2000-2024 for unemployment, 2000-2025 for income and population.

`tests/build_testdata.do` rebuilds them from the raw downloads.

## Related commands

- If you are evaluating a policy with few treated units, you can use `peerpick` to find a donor pool of similar units ("policy twins") for a before/after design. Use `strata()` and `caliper()` to limit the candidates, `path()` or `method(trajectory)` to match on the outcome before the policy, and `ledger()` to save the list. Then give the peers to `synth`, `scpi`, or `sdid` for weights and intervals, or to `didregress`, `csdid`, or `did_multiplegt` for difference-in-differences. `peerpick` does not estimate the policy's effect. [`peermatch`](https://github.com/ericabooth/peermatch-stata-public) is kept so that older do-files still run. Since version 0.3.0 it calls `peerpick` and prints the equivalent call.
- `drdid` with its `all` option puts several difference-in-differences estimators in one table. `peerpick compare` does something similar for the choice of the comparison group, which comes before estimation. In R, `cobalt` shows balance side by side for matching or weighting methods you have already run, and `caseMatch` finds the cases most similar to a case you choose.
- If you have many treated units and want an estimate as well, use official `teffects nnmatch` and `teffects psmatch`, `psmatch2`, or `kmatch`, with `tebalance` or `pstest` for balance. `cem` and `ebalance` are the full versions of the coarsened-cell and entropy methods offered here.

## Tests

```stata
cd tests
do peerpick_runall.do
```

Each file stops at the first failing `assert`.

| File | What it checks |
|---|---|
| `peerpick_test01_methods.do` | the methods on the county cross-section, against hand computations: distances, fitted values, cell membership, weight sums, convex-hull behaviour of the entropy weights, and error codes |
| `peerpick_test02_panel_subcommands.do` | the two panel methods (the trajectory distance by hand, the synthetic-control fit against equal weights and the best single donor) and the subcommands `spec`, `placebo`, and `stability` |
| `peerpick_test03_regressions.do` | stored results with `graph`, `cem` on strata alone, tie-breaking by id, string ids with spaces, option abbreviations in the replays, the reported Mahalanobis fallback, and the error for an empty pool |
| `peerpick_test04_v020.do` | against hand computations: the sample and pool covariance, `path()` and `pathweight()`, trajectory with factors (equal to `knn` with `path()` on the same data), the support numbers, constant and collinear factors, shortfall, and the stability rows for a path |
| `peerpick_test05_pruning.do` | the pruning rules and checks against counts made by hand, the status codes, the counts in `r()`, and the ledger files (`.dta` and `.csv`) |
| `peerpick_test06_v021.do` | `caliper()`, in every method that uses it, against distances computed by hand, the errors in the methods that do not use it, the `weights_unused` check, a ledger file that is the same on every run, `weights()` in the drop-one-factor runs, `if` with the panel methods, and the runs of the specification curve |
| `peerpick_test07_v030.do` | the spread column and the three distances against hand computations for eight methods, the `not_closer` check, each row of `peerpick compare` against the same method called on its own, the synthetic-control and growth rows against the panel methods, the vote counts, and the errors |
| `peerpick_test08_matches.do` | `peerpick peers` against hand computations, and the `grid`, `keep`, and `matches()` output of `peerpick compare` against direct calls |
| `peerpick_test09_validate.do` | `peerpick validate` against a hand computation and against direct calls for eight methods, that the focal unit's outcome is never used, `peers, mutual` against one call per peer, and the synthetic-control solver on paths the donors match exactly |

The tests pass on Stata 16.1 and 19.5, with `varabbrev` on and off.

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
