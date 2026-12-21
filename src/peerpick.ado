*! version 0.2.1  21dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! peerpick: choose a comparison group for one unit and check how much the
*! choice matters.  Nearest neighbours (Mahalanobis or standardized Euclidean,
*! optionally with the pre-period outcome path), coarsened cells, typology
*! cells, propensity scores, predicted values, k-means clusters, trajectory
*! distance, synthetic-control weights, entropy balancing, or a hand-picked
*! list; then pruning rules with a per-unit ledger, balance, support,
*! specification curves, placebo gaps, and leave-one-out stability.
* 0.1.1  09nov2026  graph option no longer empties r(); method(cem) with
*                   strata() and no factors keeps the whole stratum; ties
*                   at the k-th distance broken by id; string ids with
*                   spaces stay whole in r(peers), stability, and spec.
* 0.1.2  09nov2026  the subcommands keep gr() (group()) when they replay a
*                   call; a Mahalanobis request that falls back to
*                   Euclidean says so in r(distance) and r(note); an empty
*                   candidate pool exits 2001 instead of a Mata error.
* 0.1.3  20dec2026  balance column labeled sample.
* 0.2.0  20dec2026  peermatch folded in: path() and pathweight() combine the
*                   pre-period outcome path with the factors, method(trajectory)
*                   uses factors too, support line, constant and collinear
*                   factors named; covariance(sample|pool) with sample the
*                   default; pruning rules (prune(), mincell()) with a status
*                   variable, counts in r(), and a ledger() file; checks on
*                   range, outliers, sparse pools, shortfall, weights, and
*                   convergence; the subcommands count the runs they skip.
* 0.2.1  21dec2026  caliper() now works in every method that keeps the k
*                   nearest (cem, typology with factors, predicted, and
*                   trajectory ignored it before) and stops with an error in
*                   the others; weights() without distance(euclidean) says it
*                   is not used; ledger rows tied on distance are in id order.

program define peerpick, rclass
    version 16

    * ---- subcommand dispatch -------------------------------------------
    gettoken sub rest : 0, parse(" ,")
    if inlist(`"`sub'"', "spec", "placebo", "stability") {
        local 0 `"`rest'"'
        _pp_`sub' `0'
        return add
        exit
    }

    * ---- main call ------------------------------------------------------
    local cmdline `"`0'"'
    syntax [varlist(default=none numeric)] [if] [in], ID(varname) FOCal(string) ///
        [Method(string) K(integer 10) DISTance(string) STRata(varlist) ///
         CALiper(real -1) Weights(numlist >0) OUTcome(varname numeric) ///
         NAme(varname string) BINs(integer 4) GRoup(varname numeric) ///
         NCLusters(integer 5) SEED(integer 20361) TIme(varname numeric) ///
         PRE(numlist min=2 max=2 sort) POST(numlist min=2 max=2 sort) GROWth ///
         PEERS(string asis) GENerate(name) REPLACE noDISPlay LEVel(cilevel) ///
         TOLerance(real 1e-8) ITERate(integer 500) GRAPH SAVing(string asis) ///
         EXCLude(string asis) DROPFactor(varlist) COVariance(string) ///
         PATH(varlist numeric) PATHWeight(real 1) PRUne(string asis) ///
         MINCell(integer 5) LEDger(string asis) noCHECKs FACTORSonly]

    * remember the call so the subcommands can replay it, with a signature
    * of every variable the call names, so a replay on changed data stops
    global PEERPICK_last `"`cmdline'"'
    _pp_sigvars `"`cmdline'"'
    global PEERPICK_sigvars `"`s(vars)'"'
    _pp_sig `s(vars)'
    global PEERPICK_sig `"`s(sig)'"'

    _pp_core `cmdline'
    if "`display'" == "" _pp_show
    * graph dot clears r(): hold a copy for the graph, then restore it
    if "`graph'" != "" {
        tempname held
        _return hold `held'
        _return restore `held', hold
        _pp_graph, saving(`saving')
        _return restore `held'
    }
    return add
end


* =====================================================================
* _pp_core : parse, prune, select, compute; leaves everything in r()
* =====================================================================
program define _pp_core, rclass
    version 16
    syntax [varlist(default=none numeric)] [if] [in], ID(varname) FOCal(string) ///
        [Method(string) K(integer 10) DISTance(string) STRata(varlist) ///
         CALiper(real -1) Weights(numlist >0) OUTcome(varname numeric) ///
         NAme(varname string) BINs(integer 4) GRoup(varname numeric) ///
         NCLusters(integer 5) SEED(integer 20361) TIme(varname numeric) ///
         PRE(numlist min=2 max=2 sort) POST(numlist min=2 max=2 sort) GROWth ///
         PEERS(string asis) GENerate(name) REPLACE noDISPlay LEVel(cilevel) ///
         TOLerance(real 1e-8) ITERate(integer 500) GRAPH SAVing(string asis) ///
         EXCLude(string asis) DROPFactor(varlist) COVariance(string) ///
         PATH(varlist numeric) PATHWeight(real 1) PRUne(string asis) ///
         MINCell(integer 5) LEDger(string asis) noCHECKs FACTORSonly]

    local factors `varlist'
    if "`dropfactor'" != "" {
        * weights() has one number per factor, so drop the matching numbers too
        if "`weights'" != "" & `: word count `weights'' == `: word count `factors'' {
            local w0 `weights'
            local weights ""
            local j 0
            foreach v of local factors {
                local ++j
                if !`: list v in dropfactor' local weights `weights' `: word `j' of `w0''
            }
        }
        local factors : list factors - dropfactor
    }
    if "`generate'" == "" local generate pp
    if "`method'" == "" local method knn
    local method = lower("`method'")
    local okm knn cem typology pscore predicted cluster trajectory synth entropy list
    if !`: list method in okm' {
        di as err "method(`method') not recognized; choose one of: `okm'"
        exit 198
    }
    if "`distance'" == "" local distance mahalanobis
    local distance = lower("`distance'")
    if !inlist("`distance'", "mahalanobis", "euclidean") {
        di as err "distance() must be mahalanobis or euclidean"
        exit 198
    }
    if "`covariance'" == "" local covariance sample
    local covariance = lower("`covariance'")
    if !inlist("`covariance'", "sample", "pool") {
        di as err "covariance() must be sample or pool"
        exit 198
    }
    if `k' < 1 {
        di as err "k() must be at least 1"
        exit 198
    }
    if `pathweight' <= 0 {
        di as err "pathweight() must be positive"
        exit 198
    }
    if `mincell' < 1 {
        di as err "mincell() must be at least 1"
        exit 198
    }
    if `caliper' != -1 & `caliper' <= 0 {
        di as err "caliper() must be positive"
        exit 198
    }
    * caliper() needs a method that keeps the k nearest by a distance
    if `caliper' != -1 {
        if inlist("`method'", "cluster", "entropy", "list", "synth") {
            di as err "caliper() works with the methods that keep the k nearest units (knn, cem, typology, pscore, predicted, trajectory); method(`method') does not pick by distance"
            exit 198
        }
        if inlist("`method'", "cem", "typology") & "`factors'" == "" {
            di as err "caliper() needs factors (the varlist): without them every unit in the cell is a peer"
            exit 198
        }
    }
    if `"`ledger'"' != "" {
        gettoken lf lo : ledger, parse(",")
        local lf = strtrim(`"`lf'"')
        local lo : subinstr local lo "," ""
        local le = lower(substr(`"`lf'"', -4, .))
        if "`le'" != ".csv" & "`le'" != ".dta" local lf `"`lf'.dta"'
        mata: st_local("ldir", pathgetparent(st_local("lf")))
        if `"`ldir'"' != "" {
            mata: st_local("lok", strofreal(direxists(st_local("ldir"))))
            if !`lok' {
                di as err `"ledger(): folder {bf:`ldir'} does not exist; create it first (mkdir "`ldir'") or give another path"'
                exit 603
            }
        }
        if !strpos(lower(`"`lo'"'), "replace") {
            capture confirm new file `"`lf'"'
            if _rc {
                di as err `"ledger(): file {bf:`lf'} already exists; add , replace inside ledger()"'
                exit 602
            }
        }
    }

    * requirements by method
    if "`method'" == "knn" & "`factors'" == "" & "`path'" == "" {
        di as err "method(knn) needs factors (the varlist), path(), or both"
        exit 198
    }
    if inlist("`method'", "pscore", "predicted", "cluster", "entropy") & "`factors'" == "" {
        di as err "method(`method') needs a list of factors (the varlist)"
        exit 198
    }
    if "`path'" != "" & "`method'" != "knn" {
        di as err "path() works with method(knn); for long data use method(trajectory) with time(), outcome(), and pre()"
        exit 198
    }
    if "`method'" == "cem" & "`factors'" == "" & "`strata'" == "" {
        di as err "method(cem) needs factors to coarsen, strata(), or both"
        exit 198
    }
    if "`method'" == "typology" & "`strata'" == "" {
        di as err "method(typology) needs strata(): the cell is the comparison group"
        exit 198
    }
    if "`method'" == "pscore" & "`group'" == "" {
        di as err "method(pscore) needs group(varname): a 0/1 variable with the focal unit in group 1"
        exit 198
    }
    if "`method'" == "predicted" & "`outcome'" == "" {
        di as err "method(predicted) needs outcome()"
        exit 198
    }
    if inlist("`method'", "trajectory", "synth") {
        if "`time'" == "" | "`outcome'" == "" | "`pre'" == "" {
            di as err "method(`method') needs time(), outcome(), and pre(start end)"
            exit 198
        }
    }
    if "`method'" == "list" & `"`peers'"' == "" {
        di as err "method(list) needs peers(): the ids of the comparison units"
        exit 198
    }

    * ---- pruning rules ------------------------------------------------
    _pp_parse_prune `prune'
    local r_outl   = s(outliers)
    local r_outp   = s(outp)
    local r_sizes  `s(sizes)'
    local r_flags  `s(flags)'
    local r_text   `"`s(text)'"'

    * ---- panel or cross-section? ---------------------------------------
    local panel = ("`time'" != "")
    if `panel' & `r_outl' {
        di as err "prune(outliers) works with cross-sectional data (one row per unit)"
        exit 198
    }

    * ---- scope: every unit in if/in gets a status --------------------------
    tempvar ord one stat why dupid
    qui gen long `ord' = _n
    marksample touse, novarlist
    * id (and time) must be unique within the sample if/in selects, so a
    * panel can be used one period at a time with if
    qui bysort `touse' `id' `time': gen byte `dupid' = (_N > 1) & `touse'
    qui count if `dupid'
    local ndup = r(N)
    sort `ord'
    drop `dupid'
    if `ndup' > 0 {
        if `panel' di as err "`id' and `time' do not uniquely identify observations"
        else di as err "`id' does not uniquely identify observations; for panel data add time()"
        exit 459
    }
    tempvar scope
    qui gen byte `scope' = `touse'
    * one row per unit within the scope (for counting units, not rows)
    if `panel' qui bysort `scope' `id' (`time'): gen byte `one' = (_n == 1) & `scope'
    else qui gen byte `one' = `scope'
    qui gen byte `stat' = 0 if `scope'
    qui gen str244 `why' = ""

    * drop excluded ids (used by the stability subcommand)
    local idstr = (substr("`: type `id''", 1, 3) == "str")
    if `"`exclude'"' != "" {
        foreach x of local exclude {
            if `idstr' {
                qui replace `stat' = 10 if `id' == `"`x'"' & `scope'
                qui replace `touse' = 0 if `id' == `"`x'"'
            }
            else {
                qui replace `stat' = 10 if `id' == `x' & `scope'
                qui replace `touse' = 0 if `id' == `x'
            }
        }
        qui replace `why' = "excluded by exclude()" if `stat' == 10
    }

    * ---- find the focal unit ------------------------------------------
    tempvar isfocal
    qui gen byte `isfocal' = 0
    if `idstr' qui replace `isfocal' = 1 if `id' == `"`focal'"' & `touse'
    else {
        capture confirm number `focal'
        if _rc {
            if "`name'" != "" {
                qui replace `isfocal' = 1 if lower(`name') == lower(`"`focal'"') & `touse'
            }
        }
        else qui replace `isfocal' = 1 if `id' == `focal' & `touse'
    }
    if "`name'" != "" {
        qui count if `isfocal'
        if r(N) == 0 qui replace `isfocal' = 1 if lower(`name') == lower(`"`focal'"') & `touse'
        qui count if `isfocal'
        if r(N) == 0 {
            * a unique partial match on the name will do ("Webb" for "Webb County")
            qui count if strpos(lower(`name'), lower(`"`focal'"')) > 0 & `touse' & `one'
            if r(N) == 1 qui replace `isfocal' = 1 if strpos(lower(`name'), lower(`"`focal'"')) > 0 & `touse'
            else if r(N) > 1 {
                di as err `"focal("`focal'") matches `r(N)' values of `name'; give the full name or the `id' code"'
                exit 459
            }
        }
    }
    qui count if `isfocal'
    if r(N) == 0 {
        di as err `"focal unit "`focal'" not found in `id'"' _c
        if "`name'" != "" di as err " or `name'"
        else di as err ""
        exit 459
    }
    if `idstr' {
        qui levelsof `id' if `isfocal', local(focalid) clean
    }
    else {
        qui summ `id' if `isfocal', meanonly
        local focalid = r(min)
    }

    * ---- rule 1 (always): missing values -----------------------------------
    local mvars `factors' `strata' `path'
    if `panel' local mvars `mvars' `time'
    if "`group'" != "" local mvars `mvars' `group'
    if "`outcome'" != "" & !`panel' local mvars `mvars' `outcome'
    local misstext ""
    local focalmiss ""
    foreach v of local mvars {
        qui count if `isfocal' & `touse' & missing(`v')
        if r(N) > 0 local focalmiss `focalmiss' `v'
        tempvar anym
        qui bysort `id': egen byte `anym' = max(`touse' & missing(`v') & !`isfocal')
        qui count if `anym' & `one'
        if r(N) > 0 local misstext `misstext' `v' `r(N)'
        qui replace `why' = `why' + cond(`why' == "", "missing: ", ", ") + "`v'" if `touse' & missing(`v') & !`isfocal'
        qui replace `stat' = 5 if `touse' & missing(`v') & !`isfocal'
        drop `anym'
    }
    if "`focalmiss'" != "" & !`panel' {
        di as err `"focal unit "`focalid'" has missing values on: `focalmiss'"'
        exit 416
    }
    qui replace `touse' = 0 if `stat' == 5
    qui replace `isfocal' = 0 if !`touse'

    * trajectory and synth need a complete outcome path over pre()
    if inlist("`method'", "trajectory", "synth") {
        tokenize `pre'
        local p0 `1'
        local p1 `2'
        tempvar npre okp has1
        qui bysort `id': egen `npre' = total(`touse' & inrange(`time', `p0', `p1') & !missing(`outcome'))
        qui gen byte `okp' = (`npre' == `p1' - `p0' + 1)
        if "`method'" == "trajectory" & "`factors'" != "" {
            * the factors are read at the last pre period
            qui bysort `id': egen byte `has1' = max(`touse' & `time' == `p1')
            qui replace `okp' = `okp' & `has1'
            local fm1 ""
            foreach v of local factors {
                qui count if `isfocal' & `touse' & `time' == `p1' & missing(`v')
                if r(N) > 0 local fm1 `fm1' `v'
            }
            if "`fm1'" != "" {
                di as err `"focal unit "`focalid'" has missing values at `p1' on: `fm1'"'
                exit 416
            }
        }
        qui count if `isfocal' & !`okp'
        if r(N) > 0 {
            di as err "the focal unit has no complete outcome path over `p0'-`p1'"
            exit 2000
        }
        qui count if `touse' & !`okp' & `one'
        local nincomplete = r(N)
        tempvar inc
        qui bysort `id': egen byte `inc' = max(`touse' & !`okp')
        qui replace `why' = "missing: incomplete `outcome' path over `p0'-`p1'" if `inc' & `scope' & `stat' != 10
        qui replace `stat' = 5 if `inc' & `scope' & `stat' != 10
        qui replace `touse' = 0 if `inc'
        qui count if `inc' & `one'
        if r(N) > 0 local misstext `misstext' path `r(N)'
    }
    qui count if `isfocal'
    if r(N) == 0 {
        di as err `"focal unit "`focalid'" has no rows left after units with missing values were dropped"'
        exit 2000
    }

    * ---- user rules: size() and flag() ------------------------------------
    local checklist ""
    local checktext ""
    local nsizes : word count `r_sizes'
    forvalues j = 1(2)`nsizes' {
        local v   : word `j' of `r_sizes'
        local thr : word `=`j'+1' of `r_sizes'
        tempvar uv small
        * the unit's value (in a panel, its mean over its rows in the sample)
        qui bysort `id': egen double `uv' = mean(cond(`touse', `v', .))
        qui gen byte `small' = `touse' & `uv' < `thr'
        qui count if `small' & `isfocal'
        if r(N) > 0 {
            local checklist `checklist' focal_size
            local checktext `"`checktext' || the focal unit itself is below size(`v' `thr'); it is kept"'
        }
        qui replace `why' = "size: `v' = " + strofreal(`uv', "%10.0g") + " < `thr'" if `small' & !`isfocal' & `stat' == 0
        qui replace `stat' = 6 if `small' & !`isfocal' & `stat' == 0
        qui replace `touse' = 0 if `stat' == 6
        drop `uv' `small'
    }
    foreach v of local r_flags {
        tempvar uf
        qui bysort `id': egen double `uf' = max(cond(`touse', `v', .))
        qui count if `isfocal' & `uf' != 0 & `uf' < .
        if r(N) > 0 {
            local checklist `checklist' focal_flag
            local checktext `"`checktext' || the focal unit itself has flag(`v') set; it is kept"'
        }
        qui replace `why' = "flag: `v' = " + strofreal(`uf', "%10.0g") if `touse' & `uf' != 0 & `uf' < . & !`isfocal' & `stat' == 0
        qui replace `stat' = 8 if `touse' & `uf' != 0 & `uf' < . & !`isfocal' & `stat' == 0
        qui replace `touse' = 0 if `stat' == 8
        drop `uf'
    }

    * ---- outliers (Hadi test on the factors; flagged by default) ---------
    tempvar oflag odist
    qui gen byte `oflag' = .
    qui gen double `odist' = .
    local outvars `factors' `path'
    local outran 0
    local nout 0
    * Hadi's (1992, 1994) test grows with the square of the number of
    * units, so above 5,000 units in scope peerpick uses BACON (Billor,
    * Hadi, and Velleman 2000), which grows the clean subset in a few large
    * steps. Both run in Mata and leave the random-number state alone.
    local otest ""
    if !`panel' & "`outvars'" != "" & ("`checks'" == "" | `r_outl') {
        qui count if `touse'
        local otest = cond(r(N) > 5000, "BACON", "Hadi")
        qui gen byte `oflag'_h = .
        qui gen double `odist'_h = .
        local _hrc 0
        if "`otest'" == "Hadi" mata: _pp_hadi("`outvars'", "`touse'", `r_outp', "`oflag'_h", "`odist'_h")
        else mata: _pp_bacon("`outvars'", "`touse'", `r_outp', "`oflag'_h", "`odist'_h")
        if `_hrc' {
            drop `oflag'_h `odist'_h
            local hwhy = cond(`_hrc' == 2001, "too few units for the number of factors", "the factors are collinear")
            local checklist `checklist' outlier_skipped
            local checktext `"`checktext' || the outlier test did not run (`hwhy')"'
        }
        else {
            local outran 1
            qui replace `oflag' = `oflag'_h if `touse'
            qui replace `odist' = `odist'_h if `touse'
            drop `oflag'_h `odist'_h
            qui count if `isfocal' & `oflag' == 1
            if r(N) > 0 {
                local checklist `checklist' focal_outlier
                local checktext `"`checktext' || the focal unit is itself a multivariate outlier on the factors (`otest' test, p = `r_outp'); few units resemble it"'
            }
            qui count if `oflag' == 1 & !`isfocal' & `touse'
            local nout = r(N)
            if `r_outl' {
                qui replace `why' = "outlier: `otest' distance " + strofreal(`odist', "%6.3f") + " (p = `r_outp')" if `oflag' == 1 & !`isfocal' & `touse' & `stat' == 0
                qui replace `stat' = 7 if `oflag' == 1 & !`isfocal' & `touse' & `stat' == 0
                qui replace `touse' = 0 if `stat' == 7
            }
            else if `nout' > 0 {
                local checklist `checklist' outliers
                local checktext `"`checktext' || `nout' unit(s) in the sample are multivariate outliers on the factors (`otest' test, p = `r_outp'); kept: add prune(outliers) to drop them"'
            }
        }
    }

    * ---- the estimation sample, then the candidates ---------------------
    tempvar samp
    qui gen byte `samp' = `touse'
    local sampvar ""
    if "`covariance'" == "sample" local sampvar `samp'

    tempvar cand
    qui gen byte `cand' = `touse'
    if "`strata'" != "" {
        foreach s of local strata {
            if substr("`: type `s''", 1, 3) == "str" {
                qui levelsof `s' if `isfocal', local(sv) clean
                qui replace `cand' = 0 if `s' != `"`sv'"'
            }
            else {
                qui summ `s' if `isfocal', meanonly
                qui replace `cand' = 0 if `s' != r(min)
            }
        }
        qui replace `why' = "outside the focal unit's stratum (`strata')" if `touse' & !`cand' & !`isfocal' & `stat' == 0
        qui replace `stat' = 4 if `touse' & !`cand' & !`isfocal' & `stat' == 0
    }
    qui replace `cand' = 0 if `isfocal'
    qui count if `cand'
    if r(N) == 0 {
        di as err "no candidate units: the pool is empty after if/in, strata(), exclude(), and the pruning rules"
        exit 2001
    }
    qui count if `cand' & `one'
    if r(N) < `mincell' & "`checks'" == "" {
        local checklist `checklist' sparse
        local checktext `"`checktext' || only `r(N)' candidate(s) remain after strata and pruning, fewer than mincell(`mincell')"'
    }

    * ---- generated variables ------------------------------------------
    foreach v in peer w dist rank status {
        capture confirm variable `generate'_`v'
        if !_rc {
            if "`replace'" == "" {
                di as err "`generate'_`v' already exists; use replace or generate()"
                exit 110
            }
            drop `generate'_`v'
        }
    }
    qui gen byte   `generate'_peer = 0 if `touse'
    qui gen double `generate'_w    = 0 if `touse'
    qui gen double `generate'_dist = .
    qui gen int    `generate'_rank = .
    qui gen byte   `generate'_status = `stat'
    label var `generate'_peer "peerpick: 1 = comparison unit, 2 = focal"
    label var `generate'_w    "peerpick: comparison weight (sums to 1)"
    label var `generate'_dist "peerpick: distance from the focal unit"
    label var `generate'_rank "peerpick: rank by distance"
    label var `generate'_status "peerpick: what happened to the unit"
    qui replace `generate'_peer = 2 if `isfocal'
    qui replace `generate'_status = 1 if `isfocal'
    * 11 until a method marks the candidate as eligible (3, 9, or 2)
    qui replace `generate'_status = 11 if `cand'

    * ---- dispatch -------------------------------------------------------
    local note ""
    * the Mata distance code sets these globals
    global PEERPICK_distfb ""
    global PEERPICK_colnote ""
    local nfac : word count `factors'
    local wgiven = ("`weights'" != "")
    if "`weights'" != "" {
        local nw : word count `weights'
        if `nw' != `nfac' {
            di as err "weights() needs one weight per factor (`nfac')"
            exit 198
        }
    }
    else {
        local weights ""
        forvalues j = 1/`nfac' {
            local weights `weights' 1
        }
    }
    local so ""
    if "`sampvar'" != "" local so samp(`sampvar')

    * a method that stops leaves none of its variables behind
    capture noisily {
        if "`method'" == "knn"        _pp_knn        `factors', id(`id') cand(`cand') focal(`isfocal') gen(`generate') k(`k') distance(`distance') caliper(`caliper') weights(`weights') `so' path(`path') pathweight(`pathweight') `growth'
        if "`method'" == "cem"        _pp_cem        `factors', id(`id') cand(`cand') focal(`isfocal') gen(`generate') k(`k') bins(`bins') distance(`distance') caliper(`caliper') weights(`weights') `so'
        if "`method'" == "typology"   _pp_typology   `factors', id(`id') cand(`cand') focal(`isfocal') gen(`generate') k(`k') distance(`distance') caliper(`caliper') weights(`weights') `so'
        if "`method'" == "pscore"     _pp_pscore     `factors', id(`id') cand(`cand') focal(`isfocal') gen(`generate') k(`k') group(`group') caliper(`caliper') touse(`touse')
        if "`method'" == "predicted"  _pp_predicted  `factors', id(`id') cand(`cand') focal(`isfocal') gen(`generate') k(`k') outcome(`outcome') caliper(`caliper') touse(`touse')
        if "`method'" == "cluster"    _pp_cluster    `factors', id(`id') cand(`cand') focal(`isfocal') gen(`generate') nclusters(`nclusters') seed(`seed') touse(`touse')
        if "`method'" == "entropy"    _pp_entropy    `factors', id(`id') cand(`cand') focal(`isfocal') gen(`generate') tolerance(`tolerance') iterate(`iterate')
        if "`method'" == "list"       _pp_list,                  id(`id') cand(`cand') focal(`isfocal') gen(`generate') peers(`peers') factors(`factors') distance(`distance') weights(`weights') `so'
        if "`method'" == "trajectory" _pp_trajectory `factors', id(`id') cand(`cand') focal(`isfocal') gen(`generate') k(`k') time(`time') outcome(`outcome') pre(`pre') `growth' weights(`weights') distance(`distance') caliper(`caliper') pathweight(`pathweight') `so' `factorsonly'
        if "`method'" == "synth"      _pp_synth      `factors', id(`id') cand(`cand') focal(`isfocal') gen(`generate') time(`time') outcome(`outcome') pre(`pre') post(`post') tolerance(`tolerance') iterate(`iterate')
    }
    if _rc {
        local rc = _rc
        foreach v in peer w dist rank status {
            capture drop `generate'_`v'
        }
        exit `rc'
    }
    local note `"`r(note)'"'
    local fellback = (`"$PEERPICK_distfb"' != "")
    if `"$PEERPICK_distfb"' != "" & "`distance'" == "mahalanobis" {
        local fbnote "Mahalanobis distance needs more units than factors ($PEERPICK_distfb); standardized Euclidean distance was used"
        if `"`note'"' == "" local note `"`fbnote'"'
        else local note `"`note'; `fbnote'"'
        local distance euclidean
        local checklist `checklist' fallback
    }
    if `"$PEERPICK_colnote"' != "" {
        local checklist `checklist' collinear
        local checktext `"`checktext' || constant or collinear factor(s) carry no distance information and were left out of the distance:$PEERPICK_colnote"'
    }
    global PEERPICK_distfb ""
    global PEERPICK_colnote ""
    local extra_scalars `r(extra_scalars)'
    foreach s of local extra_scalars {
        local v_`s' = r(`s')
    }
    tempname pathmat
    if "`method'" == "synth" matrix `pathmat' = r(path)

    * ---- collect the peer set -----------------------------------------
    qui count if `generate'_peer == 1
    local npeers = r(N)
    if `npeers' == 0 {
        di as err "no comparison units selected; loosen the caliper, strata, bins, or pruning rules"
        foreach v in peer w dist rank status {
            capture drop `generate'_`v'
        }
        exit 2000
    }
    qui count if `generate'_peer == 1 & `one'
    local npeers = r(N)

    * weights sum to one over peer units (so over each period in a panel)
    qui summ `generate'_w if `generate'_peer == 1 & `one', meanonly
    if r(sum) > 0 qui replace `generate'_w = `generate'_w / r(sum) if `generate'_peer == 1
    else          qui replace `generate'_w = 1 / `npeers' if `generate'_peer == 1
    qui replace `generate'_w = . if `generate'_peer != 1
    qui replace `generate'_rank = . if `generate'_peer != 1
    * r(peers) lists the peers nearest first (by rank; ties and unranked
    * peers by id); ids that contain a space are each in double quotes
    local peerlist ""
    tempvar ispeer rk
    qui gen byte `ispeer' = (`generate'_peer == 1 & `one')
    qui gen double `rk' = cond(`generate'_rank < ., `generate'_rank, 1e300)
    gsort -`ispeer' `rk' `id'
    qui count if `ispeer'
    local npk = r(N)
    local spaced 0
    if `idstr' {
        forvalues i = 1/`npk' {
            if strpos(`id'[`i'], " ") local spaced 1
        }
    }
    forvalues i = 1/`npk' {
        if `idstr' {
            local u = `id'[`i']
            if `spaced' local peerlist `"`peerlist' `"`u'"'"'
            else local peerlist `"`peerlist' `u'"'
        }
        else {
            local u : di %18.0g `id'[`i']
            local peerlist `"`peerlist' `=strtrim("`u'")'"'
        }
    }
    local peerlist : list retokenize peerlist
    sort `ord'
    drop `ispeer' `rk'

    * ---- status of every unit in scope ------------------------------------
    qui replace `generate'_status = 2 if `generate'_peer == 1
    if inlist("`method'", "entropy", "synth") qui replace `generate'_status = 3 if `generate'_status == 11 & `cand'
    if `panel' {
        tempvar mn
        qui bysort `id': egen byte `mn' = min(`generate'_status)
        qui replace `generate'_status = `mn' if `scope'
        qui bysort `id': egen double `mn'_d = max(`generate'_dist)
        qui replace `generate'_dist = `mn'_d if `scope' & `generate'_status != 1
        drop `mn' `mn'_d
    }
    qui replace `why' = "" if inlist(`generate'_status, 1, 2, 3, 9, 11)
    qui replace `why' = "focal unit" if `generate'_status == 1
    qui replace `why' = "peer: rank " + strofreal(`generate'_rank) + ", distance " + strofreal(`generate'_dist, "%9.4g") + ", weight " + strofreal(`generate'_w, "%6.4f") if `generate'_status == 2
    qui replace `why' = "candidate: distance " + strofreal(`generate'_dist, "%9.4g") + "; not among the nearest" if `generate'_status == 3 & `generate'_dist < .
    qui replace `why' = "candidate: not selected" if `generate'_status == 3 & `generate'_dist >= .
    if inlist("`method'", "synth") qui replace `why' = "donor with zero weight" if `generate'_status == 3
    qui replace `why' = "distance " + strofreal(`generate'_dist, "%9.4g") + " beyond caliper(`caliper')" if `generate'_status == 9
    local cellwhy "outside the focal unit's cell"
    if "`method'" == "cluster" local cellwhy "outside the focal unit's cluster"
    if "`method'" == "pscore"  local cellwhy "not in `group' == 0, so not a candidate"
    if "`method'" == "list"    local cellwhy "not in peers()"
    qui replace `why' = "`cellwhy'" if `generate'_status == 11
    if `panel' {
        * one reason per unit: the reason on the row that set the status
        tempvar w1
        qui bysort `id' (`generate'_status): gen str244 `w1' = `why'[1]
        qui replace `why' = `w1' if `scope'
        drop `w1'
    }
    label define `generate'_status 1 "focal" 2 "peer" 3 "candidate, not picked" ///
        4 "outside stratum" 5 "pruned: missing" 6 "pruned: size" 7 "pruned: outlier" ///
        8 "pruned: flag" 9 "pruned: distance" 10 "excluded" ///
        11 "outside cell, cluster, group, or list", replace
    label values `generate'_status `generate'_status

    * ---- counts for the report, a dashboard, or a chart -------------------
    foreach c in 1 2 3 4 5 6 7 8 9 10 11 {
        qui count if `one' & `generate'_status == `c'
        local n`c' = r(N)
    }
    qui count if `one'
    local nscope = r(N)
    qui count if `one' & `samp'
    local nsamp = r(N)
    local npruned = `n5' + `n6' + `n7' + `n8' + `n9'
    local ptext "`nscope' units in scope"
    if `n10' > 0 local ptext "`ptext'; `n10' excluded"
    if `n5' > 0 {
        local mt ""
        local nm : word count `misstext'
        forvalues j = 1(2)`nm' {
            local mv : word `j' of `misstext'
            local mc : word `=`j'+1' of `misstext'
            local mt "`mt'`=cond("`mt'" == "", "", ", ")'`mv' `mc'"
        }
        local ptext "`ptext'; `n5' pruned for missing values (`mt')"
    }
    * a rule that was asked for is reported even when it drops nobody
    if "`r_sizes'" != "" {
        local stx ""
        local rs `r_sizes'
        while "`rs'" != "" {
            gettoken sv rs : rs
            gettoken st rs : rs
            local stx "`stx', `sv' < `st'"
        }
        local stx = substr("`stx'", 3, .)
        local ptext "`ptext'; `n6' pruned for size (`stx')"
    }
    if "`r_flags'" != "" local ptext "`ptext'; `n8' pruned by flag (`r_flags')"
    if `r_outl' local ptext "`ptext'; `n7' pruned as outliers (`otest', p = `r_outp')"
    if `n4' > 0 local ptext "`ptext'; `n4' outside the focal unit's stratum"
    if `n11' > 0 local ptext "`ptext'; `n11' `cellwhy'"
    if `caliper' > 0 local ptext "`ptext'; `n9' beyond the caliper"
    local ptext "`ptext'; `n3' candidate(s) not picked; `n2' peer(s)"
    * a short version of the same counts for a graph note or a dashboard label
    local pn ""
    if `n5' > 0 local pn "`pn', `n5' missing (`mt')"
    if "`r_sizes'" != "" local pn "`pn', `n6' size (`stx')"
    if "`r_flags'" != "" local pn "`pn', `n8' flag (`r_flags')"
    if `r_outl' local pn "`pn', `n7' outlier(s)"
    if `caliper' > 0 local pn "`pn', `n9' beyond caliper"
    local pn = substr("`pn'", 3, .)
    if "`pn'" == "" local pn "none"
    local pnote "`n2' peer(s) from `nscope' units; pruned: `pn'"
    if `n10' > 0 local pnote "`pnote'; `n10' excluded"
    if `n4' > 0 local pnote "`pnote'; `n4' outside stratum"

    tempname PR ST
    matrix `PR' = (`n5' \ `n6' \ `n8' \ `n7' \ `n9')
    matrix rownames `PR' = missing size flag outlier distance
    matrix colnames `PR' = units
    matrix `ST' = (`n1' \ `n2' \ `n3' \ `n4' \ `n5' \ `n6' \ `n7' \ `n8' \ `n9' \ `n10' \ `n11')
    matrix rownames `ST' = focal peer candidate stratum missing size outlier flag distance excluded cell
    matrix colnames `ST' = units

    * ---- outcome gap --------------------------------------------------
    local haveY = ("`outcome'" != "")
    if `haveY' & !`panel' {
        qui summ `outcome' if `isfocal', meanonly
        local fy = r(mean)
        qui summ `outcome' [aw = `generate'_w] if `generate'_peer == 1
        local py  = r(mean)
        local psd = r(sd)
        local gap = `fy' - `py'
        tempname W
        tempvar sel
        qui gen byte `sel' = (`generate'_peer == 1)
        mata: st_numscalar("`W'", _pp_ess(st_data(., "`generate'_w", "`sel'")))
        local ess = `W'
        if `npeers' > 1 & `psd' < . {
            local se = `psd' / sqrt(`ess')
            local tcrit = invttail(max(`ess' - 1, 1), (100 - `level') / 200)
            local lb = `gap' - `tcrit' * `se'
            local ub = `gap' + `tcrit' * `se'
        }
        else {
            local se = .
            local lb = .
            local ub = .
        }
    }
    else if `haveY' & `panel' {
        tokenize `pre'
        local p0 `1'
        local p1 `2'
        qui summ `outcome' if `isfocal' & `time' == `p1', meanonly
        local fy = r(mean)
        qui summ `outcome' [aw = `generate'_w] if `generate'_peer == 1 & `time' == `p1', meanonly
        local py = r(mean)
        local gap = `fy' - `py'
        local se = .
        local lb = .
        local ub = .
        local psd = .
        tempname W
        tempvar sel
        qui gen byte `sel' = (`generate'_peer == 1 & `time' == `p1')
        mata: st_numscalar("`W'", _pp_ess(st_data(., "`generate'_w", "`sel'")))
        local ess = `W'
    }
    else {
        local fy = .
        local py = .
        local gap = .
        local se = .
        local lb = .
        local ub = .
        local psd = .
        tempname W
        tempvar sel
        qui gen byte `sel' = (`generate'_peer == 1 & `one' == 1)
        mata: st_numscalar("`W'", _pp_ess(st_data(., "`generate'_w", "`sel'")))
        local ess = `W'
    }
    if `panel' & "`p1'" == "" {
        * panel call without pre(): read levels at the last period
        qui summ `time' if `samp', meanonly
        local p1 = r(max)
    }

    * ---- balance table on the factors (and path columns) -----------------
    tempname B
    local brows ""
    local bvars `factors' `path'
    local nb : word count `bvars'
    if `nb' > 0 {
        matrix `B' = J(`nb', 4, .)
        local j 0
        foreach v of local bvars {
            local ++j
            if `panel' {
                qui summ `v' if `isfocal' & `time' == `p1', meanonly
                local f = r(mean)
                qui summ `v' [aw = `generate'_w] if `generate'_peer == 1 & `time' == `p1'
                local pm = r(mean)
                qui summ `v' if `samp' & `time' == `p1'
            }
            else {
                qui summ `v' if `isfocal', meanonly
                local f = r(mean)
                qui summ `v' [aw = `generate'_w] if `generate'_peer == 1
                local pm = r(mean)
                qui summ `v' if `samp'
            }
            local poolm = r(mean)
            local poolsd = r(sd)
            matrix `B'[`j', 1] = `f'
            matrix `B'[`j', 2] = `pm'
            matrix `B'[`j', 3] = `poolm'
            matrix `B'[`j', 4] = cond(`poolsd' > 0 & `poolsd' < ., (`pm' - `f') / `poolsd', .)
            local brows `brows' `v'
        }
        matrix rownames `B' = `brows'
        matrix colnames `B' = focal peers sample stddiff
    }
    if "`method'" == "trajectory" & "`outcome'" != "" {
        * the outcome at each pre period, as knn shows the path() columns
        tempname BP
        local bprows ""
        local tp0 : word 1 of `pre'
        local tp1 : word 2 of `pre'
        qui levelsof `time' if `samp' & inrange(`time', `tp0', `tp1'), local(tlev)
        foreach tt of local tlev {
            qui summ `outcome' if `isfocal' & `time' == `tt', meanonly
            local f = r(mean)
            qui summ `outcome' [aw = `generate'_w] if `generate'_peer == 1 & `time' == `tt'
            local pm = r(mean)
            qui summ `outcome' if `samp' & `time' == `tt'
            local sd = r(sd)
            matrix `BP' = nullmat(`BP') \ (`f', `pm', r(mean), cond(`sd' > 0 & `sd' < ., (`pm' - `f') / `sd', .))
            local rn = substr("`outcome'", 1, 32 - strlen("`tt'")) + "`tt'"
            local bprows `bprows' `rn'
        }
        if "`bprows'" != "" {
            matrix rownames `BP' = `bprows'
            matrix colnames `BP' = focal peers sample stddiff
            if `nb' > 0 matrix `B' = `B' \ `BP'
            else matrix `B' = `BP'
            local nb = rowsof(`B')
            local brows `brows' `bprows'
        }
    }

    * ---- checks on the result ----------------------------------------------
    * support: how far the last peer is, against the typical candidate
    local kth = .
    local med = .
    local supmeth = inlist("`method'", "knn", "pscore", "predicted", "trajectory") | ("`method'" == "cem" & "`factors'" != "")
    if `supmeth' {
        qui summ `generate'_dist if `one' & `generate'_peer == 1, meanonly
        local kth = r(max)
        qui summ `generate'_dist if `one' & inlist(`generate'_status, 2, 3, 9), detail
        local med = r(p50)
        if `kth' > `med' & `kth' < . & `med' < . {
            local checklist `checklist' support
            local checktext `"`checktext' || peer `npeers' is farther from the focal unit than the median candidate: the peer set reaches past the typical candidate"'
        }
    }
    * shortfall: fewer peers than asked for
    local kmeth = inlist("`method'", "knn", "pscore", "predicted", "trajectory") | (inlist("`method'", "cem", "typology") & "`factors'" != "")
    if `kmeth' & `npeers' < `k' {
        local checklist `checklist' shortfall
        local checktext `"`checktext' || `npeers' peer(s) found, fewer than the k(`k') requested"'
    }
    * range: is the focal unit inside the candidates' range on each factor?
    if !`panel' & "`bvars'" != "" {
        local outside ""
        foreach v of local bvars {
            qui summ `v' if `cand', meanonly
            local lo = r(min)
            local hi = r(max)
            qui summ `v' if `isfocal', meanonly
            if r(mean) < `lo' | r(mean) > `hi' local outside `outside' `v'
        }
        if "`outside'" != "" {
            local checklist `checklist' range
            local checktext `"`checktext' || the focal unit lies outside every candidate's range on: `outside' (any comparison on these extrapolates)"'
        }
    }
    * weights: concentrated weights leave few effective peers
    if inlist("`method'", "entropy", "synth") & `npeers' >= 4 {
        qui summ `generate'_w if `generate'_peer == 1 & `one', meanonly
        local maxw = r(max)
        if `ess' < 0.5 * `npeers' | `maxw' > 0.25 {
            local checklist `checklist' weights
            local checktext `"`checktext' || the weights are concentrated: effective n = `: di %5.1f `ess'' of `npeers' peers, largest weight = `: di %5.3f `maxw''"'
        }
    }
    if "`method'" == "entropy" {
        if `v_converged' == 0 {
            local checklist `checklist' noconverge
            local checktext `"`checktext' || the entropy weights did not converge, so they do not balance the factors; read the balance table before using them"'
        }
    }
    * weights() enters only the standardized Euclidean distance
    if `wgiven' {
        local wused = inlist("`method'", "knn", "cem", "typology", "trajectory", "list") & ("`distance'" == "euclidean" | `fellback')
        if !`wused' {
            local checklist `checklist' weights_unused
            local checktext `"`checktext' || weights() was not used: it applies only to distance(euclidean) in the methods that measure distance on the factors"'
        }
    }
    local checktext = substr(`"`checktext'"', 5, .)

    * ---- ledger file -----------------------------------------------------------
    if `"`ledger'"' != "" {
        _pp_ledger, ledger(`ledger') id(`id') name(`name') gen(`generate') one(`one') ///
            why(`why') oflag(`oflag') odist(`odist') outran(`outran') otest(`otest') ///
            vars(`factors' `path' `strata') focal(`"`focalid'"') method(`method') ///
            factors(`factors') path(`path') strata(`strata') rules(`"`r_text'"') ///
            distance(`distance') covariance(`covariance') k(`k') caliper(`caliper')
    }

    * ---- store ------------------------------------------------------------
    return local  cmdline   `"peerpick `0'"'
    return local  method    "`method'"
    return local  distance  "`distance'"
    return local  covariance "`covariance'"
    return local  factors   "`factors'"
    return local  path      "`path'"
    return local  strata    "`strata'"
    return local  id        "`id'"
    return local  outcome   "`outcome'"
    return local  focal     `"`focalid'"'
    return local  peers     `"`peerlist'"'
    return local  generate  "`generate'"
    return local  name      "`name'"
    return local  note      `"`note'"'
    return local  prune_rules `"`r_text'"'
    return local  prune_text `"`ptext'"'
    return local  prune_note `"`pnote'"'
    return local  outlier_test "`otest'"
    return local  checks    "`checklist'"
    return local  checks_text `"`checktext'"'
    if `"`ledger'"' != "" return local ledger `"`s(ledgerfile)'"'
    return scalar k         = `npeers'
    return scalar k_asked   = `k'
    return scalar N         = `nsamp'
    return scalar N_scope   = `nscope'
    qui count if `cand' & `one'
    return scalar N_pool    = r(N)
    return scalar N_pruned  = `npruned'
    return scalar pruned_missing  = `n5'
    return scalar pruned_size     = `n6'
    return scalar pruned_flag     = `n8'
    return scalar pruned_outlier  = `n7'
    return scalar pruned_distance = `n9'
    return scalar N_excluded = `n10'
    return scalar N_stratum  = `n4'
    return scalar N_cell     = `n11'
    return scalar N_notpicked = `n3'
    return scalar n_outliers = `nout'
    return scalar kth_dist  = `kth'
    return scalar median_dist = `med'
    return scalar ess       = `ess'
    return scalar focal_y   = `fy'
    return scalar peer_y    = `py'
    return scalar peer_sd   = `psd'
    return scalar gap       = `gap'
    return scalar se        = `se'
    return scalar lb        = `lb'
    return scalar ub        = `ub'
    return scalar level     = `level'
    if "`path'" != "" | "`method'" == "trajectory" return scalar pathweight = `pathweight'
    if `panel' return scalar gap_time = `p1'
    return matrix prune  = `PR'
    return matrix status = `ST'
    if `nb' > 0 {
        mata: st_numscalar("`W'", max(abs(editmissing(st_matrix("`B'")[., 4], 0))))
        return scalar max_stddiff = `W'
        return matrix balance = `B'
    }
    sort `ord'
    foreach s of local extra_scalars {
        return scalar `s' = `v_`s''
    }
    if "`method'" == "synth" return matrix path = `pathmat'
end


* =====================================================================
* pruning rules: prune(outliers[(#)] size(varname #) flag(varname) ...)
* =====================================================================
program define _pp_parse_prune, sclass
    version 16
    sreturn clear
    local outl 0
    local outp .05
    local sizes ""
    local flagv ""
    local text ""
    local rest `"`0'"'
    while `"`rest'"' != "" {
        gettoken tok rest : rest, bind
        local low = lower(`"`tok'"')
        local L = length(`"`tok'"')
        if inlist("`low'", "outliers", "outlier") {
            local outl 1
            local text `"`text' outliers"'
            continue
        }
        local inner ""
        local key ""
        foreach kw in outliers outlier size flag {
            local n = length("`kw'") + 1
            if substr("`low'", 1, `n') == "`kw'(" & substr("`low'", -1, 1) == ")" {
                local key `kw'
                local inner = substr(`"`tok'"', `n' + 1, `L' - `n' - 1)
                continue, break
            }
        }
        local inner : subinstr local inner "," " ", all
        if inlist("`key'", "outliers", "outlier") {
            capture confirm number `inner'
            if _rc | `: word count `inner'' != 1 {
                di as err "prune(outliers(#)): # is a significance level between 0 and 1, such as .05"
                exit 198
            }
            if `inner' <= 0 | `inner' >= 1 {
                di as err "prune(outliers(#)): # is a significance level between 0 and 1, such as .05"
                exit 198
            }
            local outl 1
            local outp `inner'
            local text `"`text' outliers(`inner')"'
            continue
        }
        if "`key'" == "size" {
            if `: word count `inner'' != 2 {
                di as err "prune(size(varname #)): give a variable and a minimum, such as size(pop 5000)"
                exit 198
            }
            local v : word 1 of `inner'
            local thr : word 2 of `inner'
            unab v : `v', max(1)
            confirm numeric variable `v'
            capture confirm number `thr'
            if _rc {
                di as err "prune(size(`inner')): the minimum must be a number"
                exit 198
            }
            local sizes `sizes' `v' `thr'
            local text `"`text' size(`v' `thr')"'
            continue
        }
        if "`key'" == "flag" {
            local v = strtrim("`inner'")
            unab v : `v', max(1)
            confirm numeric variable `v'
            local flagv `flagv' `v'
            local text `"`text' flag(`v')"'
            continue
        }
        di as err `"prune(): `tok' not recognized; use outliers, outliers(#), size(varname #), or flag(varname)"'
        exit 198
    }
    sreturn local outliers `outl'
    sreturn local outp `outp'
    sreturn local sizes `sizes'
    sreturn local flags `flagv'
    sreturn local text = strtrim(`"`text'"')
end


* =====================================================================
* ledger file: one row per unit in scope, with its status and the reason
* =====================================================================
program define _pp_ledger, sclass
    version 16
    syntax, ledger(string asis) id(varname) gen(name) one(varname) why(varname) ///
        oflag(varname) odist(varname) outran(integer) focal(string) method(string) ///
        distance(string) covariance(string) k(integer) caliper(real) ///
        [name(string) vars(string) factors(string) path(string) strata(string) rules(string) otest(string)]
    gettoken fname lopts : ledger, parse(",")
    local fname = strtrim(`"`fname'"')
    local lopts : subinstr local lopts "," ""
    local replace = (strpos(lower(`"`lopts'"'), "replace") > 0)
    local ext = lower(substr(`"`fname'"', -4, .))
    if "`ext'" != ".csv" & "`ext'" != ".dta" {
        local fname `"`fname'.dta"'
        local ext ".dta"
    }
    local vars : list uniq vars
    preserve
    qui keep if `one'
    qui gen str244 pp_reason = `why'
    if `outran' {
        qui gen byte pp_outlier = `oflag'
        qui gen double pp_outlier_dist = `odist'
        label var pp_outlier "1 = multivariate outlier on the factors (`otest' test)"
        label var pp_outlier_dist "`otest' distance"
    }
    local keepv `id' `name' `gen'_status pp_reason `gen'_dist `gen'_rank `gen'_w
    if `outran' local keepv `keepv' pp_outlier pp_outlier_dist
    qui keep `keepv' `vars'
    qui decode `gen'_status, gen(pp_status_text)
    qui gen str80  pp_focal = `"`focal'"'
    qui gen str20  pp_method = "`method'"
    qui gen str244 pp_factors = strtrim(stritrim("`factors' `path'"))
    qui gen str244 pp_strata = "`strata'"
    qui gen str244 pp_rules = `"`rules'"'
    qui gen str12  pp_distance = "`distance'"
    qui gen str8   pp_covariance = "`covariance'"
    qui gen int    pp_k = `k'
    qui gen double pp_caliper = cond(`caliper' > 0, `caliper', .)
    qui gen str11  pp_date = "`c(current_date)'"
    qui gen str8   pp_version = "0.2.1"
    order `id' `name' `gen'_status pp_status_text pp_reason `gen'_rank `gen'_dist `gen'_w
    sort `gen'_status `gen'_rank `gen'_dist `id'
    label var pp_reason "why the unit has this status"
    label var pp_status_text "status as text"
    if "`ext'" == ".csv" {
        if `replace' qui export delimited using `"`fname'"', replace nolabel
        else qui export delimited using `"`fname'"', nolabel
    }
    else {
        label data "peerpick ledger for `focal' (`c(current_date)')"
        if `replace' qui save `"`fname'"', replace
        else qui save `"`fname'"'
    }
    restore
    sreturn local ledgerfile `"`fname'"'
end


* =====================================================================
* methods : each sets gen_peer = 1, gen_w, gen_dist, gen_rank on the
*           chosen units and may return r(note) and extra r() scalars
* =====================================================================

* ---- nearest neighbours -------------------------------------------
program define _pp_knn, rclass
    version 16
    syntax [varlist(numeric default=none)], id(varname) cand(varname) focal(varname) gen(name) ///
        k(integer) distance(string) caliper(real) [weights(string) samp(string) ///
        path(string) pathweight(real 1) growth]
    tempvar d dc dp
    qui gen double `d' = .
    qui gen double `dc' = 0 if `cand'
    qui gen double `dp' = 0 if `cand'
    if "`varlist'" != "" {
        qui replace `dc' = .
        mata: _pp_distvar("`varlist'", "`cand'", "`focal'", "`dc'", "`distance'", "`weights'", "`samp'")
    }
    if "`path'" != "" {
        qui replace `dp' = .
        mata: _pp_pathdist("`path'", "`cand'", "`focal'", "`samp'", "`growth'" != "", "`dp'")
    }
    * the path block, z-scored by period, is added in quadrature
    qui replace `d' = sqrt(`dc'^2 + `pathweight' * `dp'^2) if `cand'
    _pp_takek `d', id(`id') cand(`cand') gen(`gen') k(`k') caliper(`caliper')
    local note `"`r(note)'"'
    if "`path'" != "" {
        local pn "distance combines the factors with the `: word count `path''-column outcome path (z-scored by column`=cond("`growth'" != "", ", as change from the first column", "")'; path weight `pathweight')"
        if "`varlist'" == "" local pn "distance = Euclidean on the `: word count `path''-column outcome path, z-scored by column`=cond("`growth'" != "", " (change from the first column)", "")'"
        local note = cond(`"`note'"' == "", `"`pn'"', `"`pn'; `note'"')
    }
    return local note `"`note'"'
end

* ---- coarsened exact cells, then nearest within the cell -------------
program define _pp_cem, rclass
    version 16
    syntax [varlist(numeric default=none)], id(varname) cand(varname) focal(varname) gen(name) ///
        k(integer) bins(integer) distance(string) caliper(real) [weights(numlist) samp(string)]
    tempvar cell d
    qui gen byte `cell' = `cand' | `focal'
    * cut each factor into quantile bins over the pool + focal; keep the focal's bin
    foreach v of local varlist {
        tempvar b
        qui xtile `b' = `v' if `cand' | `focal', nq(`bins')
        qui summ `b' if `focal', meanonly
        qui replace `cell' = 0 if `b' != r(min)
    }
    qui replace `cell' = 0 if `focal'
    qui count if `cell'
    local ncell = r(N)
    if `ncell' == 0 {
        di as err "the focal unit's coarsened cell is empty; use fewer bins() or fewer factors"
        exit 2000
    }
    qui gen double `d' = .
    if "`varlist'" != "" {
        mata: _pp_distvar("`varlist'", "`cell'", "`focal'", "`d'", "`distance'", "`weights'", "`samp'")
    }
    else qui replace `d' = 0 if `cell'
    * with no factors every member of the cell is a peer, as in typology
    if "`varlist'" != "" _pp_takek `d', id(`id') cand(`cell') gen(`gen') k(`k') caliper(`caliper')
    else                 _pp_takek `d', id(`id') cand(`cell') gen(`gen') k(`ncell') caliper(-1)
    local tn `"`r(note)'"'
    if `"`tn'"' != "" local tn `"; `tn'"'
    return local note `"coarsened cell holds `ncell' candidate(s) on `bins' bins per factor`tn'"'
    return scalar cell_n = `ncell'
    return local extra_scalars cell_n
end

* ---- typology: the stratum is the comparison group ---------------------
program define _pp_typology, rclass
    version 16
    syntax [varlist(numeric default=none)], id(varname) cand(varname) focal(varname) gen(name) ///
        k(integer) distance(string) caliper(real) [weights(numlist) samp(string)]
    tempvar d
    qui gen double `d' = .
    if "`varlist'" != "" {
        mata: _pp_distvar("`varlist'", "`cand'", "`focal'", "`d'", "`distance'", "`weights'", "`samp'")
    }
    else qui replace `d' = 0 if `cand'
    qui count if `cand'
    local ncell = r(N)
    * every member of the cell is a peer; k() only applies when factors are given
    if "`varlist'" != "" _pp_takek `d', id(`id') cand(`cand') gen(`gen') k(`k') caliper(`caliper')
    else                 _pp_takek `d', id(`id') cand(`cand') gen(`gen') k(`ncell') caliper(-1)
    local tn `"`r(note)'"'
    if `"`tn'"' != "" local tn `"; `tn'"'
    return local note `"typology cell holds `ncell' candidate(s)`tn'"'
    return scalar cell_n = `ncell'
    return local extra_scalars cell_n
end

* ---- propensity score: nearest on the logit index among group == 0 ----
program define _pp_pscore, rclass
    version 16
    syntax varlist(numeric), id(varname) cand(varname) focal(varname) gen(name) ///
        k(integer) group(varname) caliper(real) touse(varname)
    qui summ `group' if `focal', meanonly
    if r(min) != 1 {
        di as err "the focal unit must have `group' == 1"
        exit 198
    }
    capture assert inlist(`group', 0, 1) if `touse'
    if _rc {
        di as err "`group' must be 0/1"
        exit 198
    }
    tempvar xb d
    capture qui logit `group' `varlist' if `touse', iterate(50)
    if _rc {
        di as err "logit of `group' on the factors failed (r(`=_rc'))"
        exit _rc
    }
    qui predict double `xb' if `touse', xb
    qui summ `xb' if `focal', meanonly
    local fxb = r(mean)
    qui summ `xb' if `touse'
    local sdxb = r(sd)
    qui gen double `d' = abs(`xb' - `fxb') / `sdxb' if `cand' & `group' == 0
    _pp_takek `d', id(`id') cand(`cand') gen(`gen') k(`k') caliper(`caliper')
    local tn `"`r(note)'"'
    if `"`tn'"' != "" local tn `"; `tn'"'
    return local note `"distance = |logit index - focal index| in SD units; peers drawn from `group' == 0`tn'"'
    return scalar pscore_focal = invlogit(`fxb')
    return local extra_scalars pscore_focal
end

* ---- predicted value: nearest on the fitted outcome ---------------------
program define _pp_predicted, rclass
    version 16
    syntax varlist(numeric), id(varname) cand(varname) focal(varname) gen(name) ///
        k(integer) outcome(varname) caliper(real) touse(varname)
    tempvar yhat d res
    qui regress `outcome' `varlist' if `touse'
    local r2 = e(r2)
    qui predict double `yhat' if `touse', xb
    qui predict double `res'  if `touse', residuals
    qui summ `yhat' if `focal', meanonly
    local fhat = r(mean)
    qui summ `res' if `focal', meanonly
    local fres = r(mean)
    qui gen double `d' = abs(`yhat' - `fhat') if `cand'
    _pp_takek `d', id(`id') cand(`cand') gen(`gen') k(`k') caliper(`caliper')
    local tn `"`r(note)'"'
    if `"`tn'"' != "" local tn `"; `tn'"'
    qui summ `res' if `gen'_peer == 1, meanonly
    return local note `"distance = |fitted outcome - focal fitted|; regression R2 = `: di %5.3f `r2''`tn'"'
    return scalar r2           = `r2'
    return scalar focal_fitted = `fhat'
    return scalar focal_resid  = `fres'
    return scalar peer_resid   = r(mean)
    return local extra_scalars r2 focal_fitted focal_resid peer_resid
end

* ---- k-means cluster membership ------------------------------------------
program define _pp_cluster, rclass
    version 16
    syntax varlist(numeric), id(varname) cand(varname) focal(varname) gen(name) ///
        nclusters(integer) seed(integer) touse(varname)
    tempvar d grp
    local zs ""
    foreach v of local varlist {
        tempvar z
        qui summ `v' if `cand' | `focal'
        qui gen double `z' = (`v' - r(mean)) / r(sd) if `cand' | `focal'
        local zs `zs' `z'
    }
    tempname cl
    * krandom() sets the random-number seed; put the caller's state back afterwards
    local rngstate0 = c(rngstate)
    capture noisily qui cluster kmeans `zs' if `cand' | `focal', k(`nclusters') start(krandom(`seed')) name(`cl') generate(`grp')
    local rc = _rc
    set rngstate `rngstate0'
    if `rc' exit `rc'
    qui summ `grp' if `focal', meanonly
    local fg = r(min)
    tempvar incl
    qui gen byte `incl' = `cand' & `grp' == `fg'
    qui count if `incl'
    local n = r(N)
    if `n' == 0 {
        di as err "the focal unit is alone in its cluster; use fewer nclusters()"
        exit 2000
    }
    qui gen double `d' = .
    local w ""
    foreach v of local varlist {
        local w `w' 1
    }
    mata: _pp_distvar("`varlist'", "`incl'", "`focal'", "`d'", "euclidean", "`w'")
    _pp_takek `d', id(`id') cand(`incl') gen(`gen') k(`n') caliper(-1)
    cluster drop `cl'
    return local note "focal unit is in cluster `fg' of `nclusters' (k-means on standardized factors, seed `seed'); all members are peers"
    return scalar cluster_n = `n'
    return local extra_scalars cluster_n
end

* ---- entropy balancing: weights so the peer means equal the focal values --
program define _pp_entropy, rclass
    version 16
    syntax varlist(numeric), id(varname) cand(varname) focal(varname) gen(name) ///
        tolerance(real) iterate(integer)
    tempname conv maximb
    mata: _pp_ebal_run("`varlist'", "`cand'", "`focal'", "`gen'", `tolerance', `iterate', "`conv'", "`maximb'")
    qui count if `gen'_peer == 1
    local n = r(N)
    if `conv' == 1 local note "entropy weights converged; weighted peer means match the focal unit (max |std diff| = `: di %6.4f `maximb'')"
    else local note "entropy weights did not converge: the focal unit is probably outside the convex hull of the pool (max |std diff| = `: di %6.4f `maximb'')"
    return local note "`note'"
    return scalar converged = `conv'
    return scalar maximb    = `maximb'
    return local extra_scalars converged maximb
end

* ---- a hand-picked list ------------------------------------------------
program define _pp_list, rclass
    version 16
    syntax, id(varname) cand(varname) focal(varname) gen(name) peers(string asis) ///
        [factors(varlist) distance(string) weights(numlist) samp(string)]
    local idstr = (substr("`: type `id''", 1, 3) == "str")
    tempvar incl d
    qui gen byte `incl' = 0
    local missing ""
    foreach p of local peers {
        if `idstr' qui count if `id' == `"`p'"' & `cand'
        else       qui count if `id' == `p' & `cand'
        if r(N) == 0 local missing `"`missing' `p'"'
        if `idstr' qui replace `incl' = 1 if `id' == `"`p'"' & `cand'
        else       qui replace `incl' = 1 if `id' == `p' & `cand'
    }
    if `"`missing'"' != "" di as txt "note: not in the pool and ignored:`missing'"
    qui gen double `d' = .
    if "`factors'" != "" {
        mata: _pp_distvar("`factors'", "`incl'", "`focal'", "`d'", "`distance'", "`weights'", "`samp'")
    }
    else qui replace `d' = 0 if `incl'
    qui count if `incl'
    _pp_takek `d', id(`id') cand(`incl') gen(`gen') k(`=r(N)') caliper(-1)
    return local note "comparison units supplied by hand"
end

* ---- trajectory: distance on the outcome path over the pre window ---------
program define _pp_trajectory, rclass
    version 16
    syntax [varlist(numeric default=none)], id(varname) cand(varname) focal(varname) gen(name) ///
        k(integer) time(varname) outcome(varname) pre(numlist) caliper(real) [growth weights(string) ///
        distance(string) pathweight(real 1) samp(string) factorsonly]
    tokenize `pre'
    local p0 `1'
    local p1 `2'
    if "`factorsonly'" != "" & "`varlist'" == "" {
        di as err "factorsonly needs factors"
        exit 198
    }
    tempvar d
    qui gen double `d' = .
    mata: _pp_traj("`id'", "`time'", "`outcome'", "`cand'", "`focal'", `p0', `p1', "`growth'" != "", "`d'", "`samp'")
    local what = cond("`growth'" != "", "change since `p0'", "level")
    local note "distance = Euclidean on the `what' of `outcome' at each period `p0'-`p1', standardized by period"
    if "`varlist'" != "" {
        * factors at the last pre period, added in quadrature with the path
        tempvar c1 f1 s1v dc dcu
        qui gen byte `c1' = `cand' & `time' == `p1'
        qui gen byte `f1' = `focal' & `time' == `p1'
        local s1 ""
        if "`samp'" != "" {
            qui gen byte `s1v' = `samp' & `time' == `p1'
            local s1 `s1v'
        }
        qui gen double `dc' = .
        mata: _pp_distvar("`varlist'", "`c1'", "`f1'", "`dc'", "`distance'", "`weights'", "`s1'")
        qui bysort `id': egen double `dcu' = max(`dc')
        if "`factorsonly'" != "" {
            * used by peerpick stability: the factors alone, on the units with a complete path
            qui replace `d' = `dcu' if `d' < . & `dcu' < .
            local note "distance = the factors at `p1' only (the path of `outcome' is not used)"
        }
        else {
            qui replace `d' = sqrt(`dcu'^2 + `pathweight' * `d'^2) if `d' < . & `dcu' < .
            local note "distance combines the factors at `p1' with the `what' of `outcome' over `p0'-`p1' (z-scored by period; path weight `pathweight')"
        }
    }
    * d is filled on every row of a unit; takek works on one row per unit, the
    * unit's first candidate row (if/in may leave out earlier periods)
    tempvar one dd
    qui bysort `id' `cand' (`time'): gen byte `one' = (_n == 1) & `cand'
    qui gen double `dd' = `d' if `one'
    _pp_takek `dd', id(`id') cand(`cand') gen(`gen') k(`k') caliper(`caliper') onlyset(`one')
    local tn `"`r(note)'"'
    if `"`tn'"' != "" local note `"`note'; `tn'"'
    * spread the flags to every row of the unit
    foreach v in peer w dist rank status {
        qui bysort `id' (`one'): replace `gen'_`v' = `gen'_`v'[_N] if `cand'
    }
    return local note "`note'"
end

* ---- synthetic control: nonnegative weights summing to one -----------------
program define _pp_synth, rclass
    version 16
    syntax [varlist(numeric default=none)], id(varname) cand(varname) focal(varname) gen(name) ///
        time(varname) outcome(varname) pre(numlist) [post(numlist)] tolerance(real) iterate(integer)
    tokenize `pre'
    local p0 `1'
    local p1 `2'
    if "`post'" != "" {
        tokenize `post'
        local q0 `1'
        local q1 `2'
    }
    else {
        qui summ `time' if `cand' | `focal', meanonly
        local q0 = `p1' + 1
        local q1 = r(max)
        if `q0' > `q1' local q1 = `q0'
    }
    tempname rmspe path
    mata: _pp_synth_run("`id'", "`time'", "`outcome'", "`varlist'", "`cand'", "`focal'", `p0', `p1', `q0', `q1', "`gen'", `tolerance', `iterate', "`rmspe'", "`path'")
    tempvar one
    qui bysort `id' `cand' (`time'): gen byte `one' = (_n == 1) & `cand'
    qui count if `gen'_peer == 1 & `one'
    local n = r(N)
    * mean gap and RMSPE over the post window
    tempname gpost rpost
    mata: _pp_postgap("`path'", `p1', "`gpost'", "`rpost'")
    return local note "nonnegative weights summing to one fitted on `outcome' `p0'-`p1'; `n' donor(s) with positive weight; pre-period RMSPE = `: di %8.4g `rmspe''"
    return scalar rmspe_pre = `rmspe'
    return scalar rmspe_post = `rpost'
    return scalar gap_post  = `gpost'
    return scalar donors    = `n'
    return local extra_scalars rmspe_pre rmspe_post gap_post donors
    return matrix path = `path'
end

* ---- shared: keep the k nearest candidates by a distance variable ---------
program define _pp_takek, rclass
    version 16
    syntax varname, id(varname) cand(varname) gen(name) k(integer) caliper(real) [onlyset(varname)]
    tempvar r elig
    qui gen byte `elig' = `cand' & `varlist' < .
    if "`onlyset'" != "" qui replace `elig' = 0 if !`onlyset'
    qui gen double `r' = `varlist' if `elig'
    if `caliper' >= 0 qui replace `r' = . if `r' > `caliper'
    * ties at the k-th distance are broken by id, not by the sort order
    sort `r' `id', stable
    qui gen long `gen'_rank_tmp = _n if `r' < .
    qui replace `gen'_peer = 1 if `gen'_rank_tmp <= `k' & `r' < .
    qui replace `gen'_w    = 1 if `gen'_peer == 1
    * every eligible candidate keeps its distance; ranks go to the peers
    qui replace `gen'_dist = `varlist' if `elig'
    qui replace `gen'_rank = `gen'_rank_tmp if `gen'_peer == 1
    qui replace `gen'_status = 3 if `elig'
    if `caliper' >= 0 qui replace `gen'_status = 9 if `elig' & `varlist' > `caliper'
    qui replace `gen'_status = 2 if `gen'_peer == 1
    drop `gen'_rank_tmp
    qui count if `gen'_peer == 1
    local n = r(N)
    if `caliper' >= 0 & `n' < `k' {
        qui summ `varlist' if `elig', meanonly
        return local note "caliper(`caliper') left `n' of the `k' requested; the nearest candidate is at distance `: di %6.3f r(min)'"
    }
end


* =====================================================================
* display and graph
* =====================================================================
program define _pp_show
    version 16
    local method   `r(method)'
    local focal    `"`r(focal)'"'
    local gen      `r(generate)'
    local id       `r(id)'
    local outcome  `r(outcome)'
    local factors  `r(factors)'
    local strata   `r(strata)'
    local k        = r(k)
    local npool    = r(N_pool)
    local note     `"`r(note)'"'
    local ptext    `"`r(prune_text)'"'
    local ctext    `"`r(checks_text)'"'
    local rules    `"`r(prune_rules)'"'
    local kth      = r(kth_dist)
    local med      = r(median_dist)
    local ledger   `"`r(ledger)'"'
    tempname B
    local haveB = ("`factors'" != "")
    if `haveB' matrix `B' = r(balance)
    local gaptime = r(gap_time)
    local gpost = r(gap_post)
    local rpost = r(rmspe_post)
    local gap  = r(gap)
    local fy   = r(focal_y)
    local py   = r(peer_y)
    local se   = r(se)
    local lb   = r(lb)
    local ub   = r(ub)
    local ess  = r(ess)
    local lev  = r(level)

    di
    di as txt "peerpick: " as res "`method'" as txt " comparison group for " as res `"`focal'"' as txt " (`id')"
    if "`strata'" != "" di as txt "  within strata: " as res "`strata'"
    if "`factors'" != "" di as txt "  factors: " as res "`factors'"
    if `"`note'"' != "" di as txt "  `note'"
    di as txt "  pool: " as res `npool' as txt " candidate(s); selected: " as res `k' _c
    if abs(`ess' - `k') > 1e-6 di as txt " (effective n = " as res %6.1f `ess' as txt ")"
    else di
    if `"`rules'"' != "" di as txt "  pruning rules: " as res `"`rules'"'
    di as txt "  units: `ptext'"
    if `kth' < . & `med' < . {
        di as txt "  support: peer `k' is at distance " as res %6.3f `kth' as txt "; the median candidate is at " as res %6.3f `med'
    }
    while `"`ctext'"' != "" {
        local p = strpos(`"`ctext'"', " || ")
        if `p' == 0 {
            local one `"`ctext'"'
            local ctext ""
        }
        else {
            local one = substr(`"`ctext'"', 1, `p' - 1)
            local ctext = substr(`"`ctext'"', `p' + 4, .)
        }
        di as txt "  check: " as res `"`one'"'
    }
    if `"`ledger'"' != "" di as txt `"  ledger written to {bf:`ledger'}"'

    * balance table
    if `haveB' {
        di
        di as txt "  balance on the factors (std diff = (peer mean - focal) / sample SD)"
        di as txt "  {hline 64}"
        di as txt "  " %-20s "factor" %11s "focal" %11s "peers" %11s "sample" %10s "std diff"
        di as txt "  {hline 64}"
        local rn : rownames `B'
        local i 0
        foreach v of local rn {
            local ++i
            di as txt "  " %-20s abbrev("`v'", 20) as res %11.3g `B'[`i',1] %11.3g `B'[`i',2] %11.3g `B'[`i',3] %10.2f `B'[`i',4]
        }
        di as txt "  {hline 64}"
    }

    * outcome gap
    if "`outcome'" != "" & `fy' < . {
        di
        if `gaptime' < . di as txt "  outcome " as res "`outcome'" as txt " at " as res `gaptime' as txt ": focal = " _c
        else di as txt "  outcome " as res "`outcome'" as txt ": focal = " _c
        di as res %7.3g `fy' as txt ", peers = " as res %7.3g `py' as txt ", gap = " as res %7.3g `gap' _c
        if `se' < . di as txt "  [`lev'% CI " as res %6.3g `lb' as txt ", " as res %6.3g `ub' as txt "]"
        else di
        if `gpost' < . di as txt "  post-period: mean gap = " as res %7.3g `gpost' as txt ", RMSPE = " as res %7.3g `rpost' as txt "; path in r(path)"
    }
    di
    di as txt "  comparison units are flagged in " as res "`gen'_peer" as txt " (weights in " as res "`gen'_w" as txt "); every unit's status is in " as res "`gen'_status" as txt "; ids in r(peers)"
    di
end

program define _pp_graph
    version 16
    syntax [, saving(string asis)]
    local gen     `r(generate)'
    local id      `r(id)'
    local outcome `r(outcome)'
    local focal   `"`r(focal)'"'
    local name    `r(name)'
    local pnote   `"`r(prune_note)'"'
    if "`outcome'" == "" {
        di as txt "graph needs outcome()"
        exit
    }
    local py = r(peer_y)
    tempvar lab yp yf
    local idstr = (substr("`: type `id''", 1, 3) == "str")
    if "`name'" != ""  qui gen str `lab' = `name' if inlist(`gen'_peer, 1, 2)
    else if `idstr'    qui gen str `lab' = `id' if inlist(`gen'_peer, 1, 2)
    else               qui gen str `lab' = string(`id') if inlist(`gen'_peer, 1, 2)
    qui gen double `yp' = `outcome' if `gen'_peer == 1
    qui gen double `yf' = `outcome' if `gen'_peer == 2
    * title: the focal unit's name when name() was given, else its id
    local ftitle `"`focal'"'
    if "`name'" != "" {
        qui levelsof `lab' if `gen'_peer == 2, local(fl) clean
        if `"`fl'"' != "" local ftitle `"`fl'"'
    }
    label var `yp' "comparison units"
    label var `yf' "focal unit"
    local sv ""
    if `"`saving'"' != "" local sv saving(`saving')
    graph dot (asis) `yp' `yf' if inlist(`gen'_peer, 1, 2), over(`lab', sort(`outcome') descending label(labsize(small))) ///
        marker(1, msymbol(O) mcolor("12 85 165")) marker(2, msymbol(D) msize(medlarge) mcolor("242 104 82")) ///
        yline(`py', lpattern(dash) lcolor("242 104 82")) ///
        ytitle("`outcome'") title(`"`ftitle' and its comparison group"', size(medsmall)) ///
        legend(order(2 1) rows(1) size(small) position(6)) graphregion(margin(l+4 r+2)) ///
        note(`"dashed line: weighted peer mean"' `"`pnote'"', size(vsmall)) `sv'
end


* =====================================================================
* subcommands : spec, placebo, stability.  All replay the last call.
* =====================================================================
program define _pp_replay, sclass
    * returns the stored command line in s(cmd)
    version 16
    sreturn clear
    if `"$PEERPICK_last"' == "" {
        di as err "run peerpick first; the subcommands replay the last call"
        exit 301
    }
    * the data must be the data of that call
    local sv `"$PEERPICK_sigvars"'
    local missv ""
    foreach v of local sv {
        capture confirm variable `v', exact
        if _rc local missv `missv' `v'
    }
    if "`missv'" != "" {
        di as err "the variable(s) `missv' of the last peerpick call are no longer in memory;"
        di as err "load the data again and rerun peerpick before peerpick spec, placebo, or stability"
        exit 459
    }
    _pp_sig `sv'
    if `"`s(sig)'"' != `"$PEERPICK_sig"' {
        di as err "the data in memory changed since the last peerpick call (in: `sv');"
        di as err "rerun peerpick on these data before peerpick spec, placebo, or stability"
        exit 459
    }
    sreturn clear
    * replay with replace and nodisplay, whatever the original call had
    _pp_rebuild, cmd(`"$PEERPICK_last"') drop(replace nodisplay graph saving ledger nochecks) add(replace nodisplay nochecks)
end

* the variables a command line names: every word that is a variable's exact name
program define _pp_sigvars, sclass
    version 16
    args cmd
    local words = ustrregexra(`"`cmd'"', "[^A-Za-z0-9_]+", " ")
    local vars ""
    foreach w of local words {
        capture confirm variable `w', exact
        if !_rc local vars `vars' `w'
    }
    local vars : list uniq vars
    sreturn local vars `"`vars'"'
end

* an order-free signature of the named variables (sorting does not change it)
program define _pp_sig, sclass
    version 16
    syntax [anything]
    if "`anything'" == "" {
        sreturn local sig "none"
        exit
    }
    preserve
    qui keep `anything'
    qui sort `anything'
    qui _datasignature `anything', nonames
    local sig `"`r(datasignature)'"'
    restore
    if `"`sig'"' == "" local sig "unknown"
    sreturn local sig `"`sig'"'
end

* strip an option (and its argument) from a command line, then append new ones
program define _pp_rebuild, sclass
    version 16
    syntax, cmd(string) [drop(string) add(string)]
    local 0 `"`cmd'"'
    syntax [anything] [if] [in], [*]
    local lhs `"`anything' `if' `in'"'
    * tokenise options respecting parentheses
    local kept ""
    local rest `"`options'"'
    while `"`rest'"' != "" {
        gettoken tok rest : rest, bind
        local tname = lower(`"`tok'"')
        if strpos(`"`tname'"', "(") > 0 local tname = substr(`"`tname'"', 1, strpos(`"`tname'"', "(") - 1)
        local hit 0
        foreach d of local drop {
            * an abbreviation matches only when it is at least as long as
            * the minimum the peerpick syntax allows (gr() is group(),
            * not graph); names not listed must be spelled out
            local minlen = length("`d'")
            if      "`d'" == "nodisplay"  local minlen 6
            else if "`d'" == "saving"     local minlen 3
            else if "`d'" == "focal"      local minlen 3
            else if "`d'" == "generate"   local minlen 3
            else if "`d'" == "exclude"    local minlen 4
            else if "`d'" == "dropfactor" local minlen 5
            else if "`d'" == "distance"   local minlen 4
            else if "`d'" == "strata"     local minlen 3
            else if "`d'" == "ledger"     local minlen 3
            else if "`d'" == "nochecks"   local minlen 7
            else if "`d'" == "path"       local minlen 4
            else if "`d'" == "pathweight" local minlen 5
            else if "`d'" == "growth"     local minlen 4
            else if "`d'" == "factorsonly" local minlen 7
            if length("`tname'") >= `minlen' & substr("`d'", 1, length("`tname'")) == "`tname'" local hit 1
        }
        if !`hit' local kept `"`kept' `tok'"'
    }
    sreturn local cmd `"`lhs', `kept' `add'"'
end

* ---- specification curve ----------------------------------------------
program define _pp_spec, rclass
    version 16
    syntax [, K(numlist integer >0) DISTance(string) DROPone noSTRata GRAPH SAVing(string asis) noDISPlay]
    _pp_replay
    local base `"`s(cmd)'"'
    qui _pp_core `base'
    local method `r(method)'
    local factors `r(factors)'
    local basegap = r(gap)
    local basek   = r(k)
    local basedist `r(distance)'
    local basepeers `"`r(peers)'"'
    local basestrata `r(strata)'
    local outcome `r(outcome)'
    local gen `r(generate)'
    if "`outcome'" == "" {
        di as err "the specification curve needs outcome() in the peerpick call"
        exit 198
    }
    if "`k'" == "" local k `basek'
    if "`distance'" == "" local dists `basedist'
    else if "`distance'" == "all" local dists mahalanobis euclidean
    else local dists `distance'
    * distance() changes the group only when the method measures distance on the factors
    if !inlist("`method'", "knn", "cem", "typology", "trajectory") | "`factors'" == "" local dists `basedist'
    local drops "none"
    if "`dropone'" != "" local drops `drops' `factors'
    local stratas keep
    * a no-strata run differs only if the call has strata(); typology cannot run without it
    if "`strata'" != "" & "`basestrata'" != "" & "`method'" != "typology" local stratas keep none

    tempname S
    local nspec 0
    local nfail 0
    local labels ""
    foreach kk of local k {
        foreach dd of local dists {
            foreach df of local drops {
                foreach st of local stratas {
                    local adds `"k(`kk') distance(`dd') generate(`gen') replace nodisplay"'
                    local dropopts k distance generate replace nodisplay graph saving
                    if "`df'" != "none" local adds `"`adds' dropfactor(`df')"'
                    if "`st'" == "none" local dropopts `dropopts' strata
                    _pp_rebuild, cmd(`"`base'"') drop(`dropopts') add(`adds')
                    capture qui _pp_core `s(cmd)'
                    if _rc {
                        local ++nfail
                        continue
                    }
                    local ++nspec
                    * Jaccard with the base peer set
                    local cur `"`r(peers)'"'
                    local inter : list basepeers & cur
                    local union : list basepeers | cur
                    local jac = `: word count `inter'' / max(`: word count `union'', 1)
                    matrix `S' = nullmat(`S') \ (`nspec', `kk', ("`dd'" == "mahalanobis"), ("`df'" != "none"), ("`st'" == "keep"), r(k), r(gap), r(lb), r(ub), `jac')
                    local lab "k=`kk' `=substr("`dd'",1,4)'"
                    if "`df'" != "none" local lab "`lab' -`df'"
                    if "`st'" == "none" local lab "`lab' nostrata"
                    local labels `"`labels' "`lab'""'
                }
            }
        }
    }
    * restore the base run so the generated variables match the original call
    qui _pp_core `base'
    if `nspec' == 0 {
        di as err "no specification found a comparison group (`nfail' tried); loosen the caliper, strata, or bins"
        exit 2000
    }
    matrix colnames `S' = spec k mahalanobis dropped strata npeers gap lb ub jaccard
    mata: st_local("gmin", strofreal(min(st_matrix("`S'")[.,7]))); mata: st_local("gmax", strofreal(max(st_matrix("`S'")[.,7])))
    if "`display'" == "" {
        di
        di as txt "peerpick spec: " as res `nspec' as txt " specification(s)" _c
        if `nfail' > 0 di as txt " (`nfail' skipped: no comparison group)" _c
        di as txt "; base gap = " as res %7.3g `basegap'
        di as txt "  {hline 70}"
        di as txt "  " %-26s "specification" %7s "peers" %10s "gap" %18s "interval" %9s "jaccard"
        di as txt "  {hline 70}"
        forvalues i = 1/`nspec' {
            local lab : word `i' of `labels'
            di as txt "  " %-26s "`lab'" as res %7.0f `S'[`i',6] %10.3g `S'[`i',7] ///
               "  [" %7.3g `S'[`i',8] ", " %7.3g `S'[`i',9] "]" %9.2f `S'[`i',10]
        }
        di as txt "  {hline 70}"
        di as txt "  gap ranges from " as res %7.3g `gmin' as txt " to " as res %7.3g `gmax' as txt " across specifications"
        di
    }
    if "`graph'" != "" {
        preserve
        qui clear
        qui svmat `S', names(col)
        qui gen double lo = min(lb, gap)
        qui gen double hi = max(ub, gap)
        sort gap
        qui gen int order = _n
        local sv ""
        if `"`saving'"' != "" local sv saving(`saving')
        twoway (rcap lo hi order, lcolor("190 190 190")) ///
               (scatter gap order, msymbol(O) mcolor("12 85 165")), ///
            yline(`basegap', lpattern(dash) lcolor("242 104 82")) yline(0, lcolor(gs10)) ///
            xtitle("specification, sorted by gap") ytitle("focal minus peers") legend(off) ///
            title("Specification curve", size(medsmall)) note("dashed: gap in the base call", size(vsmall)) `sv'
        restore
    }
    return matrix specs = `S'
    return scalar n_spec = `nspec'
    return scalar n_failed = `nfail'
    return scalar gap_min = `gmin'
    return scalar gap_max = `gmax'
    return scalar gap_base = `basegap'
end

* ---- placebo: every unit in the sample as the focal --------------------------------
program define _pp_placebo, rclass
    version 16
    syntax [, GRAPH SAVing(string asis) noDISPlay]
    _pp_replay
    local base `"`s(cmd)'"'
    qui _pp_core `base'
    local id `r(id)'
    local gen `r(generate)'
    local outcome `r(outcome)'
    local basegap = r(gap)
    local focal `"`r(focal)'"'
    if "`outcome'" == "" {
        di as err "placebo needs outcome() in the peerpick call"
        exit 198
    }
    local idstr = (substr("`: type `id''", 1, 3) == "str")
    * every unit in the estimation sample of the base run, the focal included
    tempvar pool
    qui gen byte `pool' = `gen'_peer < .
    if `idstr' qui levelsof `id' if `pool', local(units)
    else       qui levelsof `id' if `pool', local(units) clean
    tempname P
    local n 0
    local nfail 0
    foreach u of local units {
        local uu : subinstr local u `"""' "", all
        _pp_rebuild, cmd(`"`base'"') drop(focal generate replace nodisplay graph saving) add(`"focal(`uu') generate(`gen') replace nodisplay"')
        capture qui _pp_core `s(cmd)'
        if _rc {
            local ++nfail
            continue
        }
        local ++n
        matrix `P' = nullmat(`P') \ (r(gap), r(k), (`"`uu'"' == `"`focal'"'))
    }
    qui _pp_core `base'
    matrix colnames `P' = gap npeers focal
    tempname W
    mata: _pp_placebo_stats("`P'", `basegap', "`W'")
    local share = `W'[1,1]
    local pct   = `W'[1,2]
    if "`display'" == "" {
        di
        di as txt "peerpick placebo: " as res `n' as txt " unit(s) each treated as the focal" _c
        if `nfail' > 0 di as txt " (`nfail' skipped: no comparison group)"
        else di
        di as txt "  focal gap = " as res %7.3g `basegap' as txt "; share of placebo |gaps| at least this large = " as res %5.3f `share'
        di as txt "  the focal gap is at the " as res %4.1f `=100*`pct'' as txt "th percentile of all gaps"
        di
    }
    if "`graph'" != "" {
        preserve
        qui clear
        qui svmat `P', names(col)
        local sv ""
        if `"`saving'"' != "" local sv saving(`saving')
        twoway (histogram gap, color("190 190 190") lcolor(white)), ///
            xline(`basegap', lcolor("242 104 82") lwidth(medthick)) ///
            xtitle("gap when each unit is the focal") ytitle("density") ///
            title("Placebo gaps", size(medsmall)) note("red line: the focal unit", size(vsmall)) `sv'
        restore
    }
    return matrix placebo = `P'
    return scalar n_placebo = `n'
    return scalar n_failed  = `nfail'
    return scalar share_ge  = `share'
    return scalar pctile    = `pct'
    return scalar gap_base  = `basegap'
end

* ---- stability: drop each peer, drop each factor ---------------------------
program define _pp_stability, rclass
    version 16
    syntax [, noDISPlay]
    _pp_replay
    local base `"`s(cmd)'"'
    qui _pp_core `base'
    local gen `r(generate)'
    local factors `r(factors)'
    local path `r(path)'
    local method `r(method)'
    local outcome `r(outcome)'
    local basegap = r(gap)
    local basepeers `"`r(peers)'"'
    local id `r(id)'
    local idstr = (substr("`: type `id''", 1, 3) == "str")

    * A. drop each peer from the pool and re-pick
    tempname L
    local n 0
    local nfa 0
    foreach u of local basepeers {
        local uu : subinstr local u `"""' "", all
        * quote the id so a string id with spaces is excluded whole
        if `idstr' local xq `"exclude(`"`uu'"')"'
        else       local xq `"exclude(`uu')"'
        _pp_rebuild, cmd(`"`base'"') drop(exclude generate replace nodisplay graph saving) add(`"`xq' generate(`gen') replace nodisplay"')
        capture qui _pp_core `s(cmd)'
        if _rc {
            local ++nfa
            continue
        }
        local ++n
        local cur `"`r(peers)'"'
        local inter : list basepeers & cur
        local union : list basepeers | cur
        matrix `L' = nullmat(`L') \ (r(gap), r(k), `: word count `inter'' / max(`: word count `union'', 1))
    }
    if `n' > 0 matrix colnames `L' = gap npeers jaccard

    * B. drop each factor, then (with a path) the whole factor or path block
    local tries ""
    foreach v of local factors {
        local tries `"`tries' "`v'""'
    }
    local pathrun = ("`path'" != "" | "`method'" == "trajectory")
    if `pathrun' & "`factors'" != "" {
        local tries `"`tries' "covariates_only""'
        local tries `"`tries' "path_only""'
    }
    tempname F
    local nf 0
    local nfb 0
    local flabels ""
    foreach t of local tries {
        if "`t'" == "covariates_only" & "`method'" == "trajectory" {
            _pp_rebuild, cmd(`"`base'"') drop(factorsonly generate replace nodisplay graph saving) add(`"factorsonly generate(`gen') replace nodisplay"')
        }
        else if "`t'" == "covariates_only" {
            _pp_rebuild, cmd(`"`base'"') drop(path pathweight generate replace nodisplay graph saving) add(`"generate(`gen') replace nodisplay"')
        }
        else if "`t'" == "path_only" {
            _pp_rebuild, cmd(`"`base'"') drop(dropfactor generate replace nodisplay graph saving) add(`"dropfactor(`factors') generate(`gen') replace nodisplay"')
        }
        else {
            _pp_rebuild, cmd(`"`base'"') drop(dropfactor generate replace nodisplay graph saving) add(`"dropfactor(`t') generate(`gen') replace nodisplay"')
        }
        capture qui _pp_core `s(cmd)'
        if _rc {
            local ++nfb
            continue
        }
        local ++nf
        local cur `"`r(peers)'"'
        local inter : list basepeers & cur
        local union : list basepeers | cur
        matrix `F' = nullmat(`F') \ (r(gap), r(k), `: word count `inter'' / max(`: word count `union'', 1), `: word count `inter'')
        local flabels `flabels' `t'
    }
    if `nf' > 0 {
        matrix colnames `F' = gap npeers jaccard shared
        matrix rownames `F' = `flabels'
    }
    qui _pp_core `base'

    if "`display'" == "" {
        di
        local hasgap = (`basegap' < .)
        if `hasgap' di as txt "peerpick stability: base gap = " as res %7.3g `basegap' as txt " with " as res `: word count `basepeers'' as txt " comparison unit(s)"
        else di as txt "peerpick stability: base set of " as res `: word count `basepeers'' as txt " comparison unit(s); no outcome(), so overlap only"
        if `n' > 0 {
            mata: st_local("a", strofreal(min(st_matrix("`L'")[.,1]))); mata: st_local("b", strofreal(max(st_matrix("`L'")[.,1])))
            mata: st_local("j", strofreal(mean(st_matrix("`L'")[.,3])))
            if `hasgap' di as txt "  A. leave one comparison unit out and re-pick (`n' runs): gap from " as res %7.3g `a' as txt " to " as res %7.3g `b' ///
               as txt "; mean overlap with the base set = " as res %4.2f `j'
            else di as txt "  A. leave one comparison unit out and re-pick (`n' runs): mean overlap with the base set = " as res %4.2f `j'
        }
        if `nfa' > 0 di as txt "     (`nfa' run(s) skipped: no comparison group)"
        if `nf' > 0 {
            di as txt "  B. drop one ingredient and re-pick:"
            di as txt "  {hline 60}"
            if `hasgap' di as txt "  " %-20s "dropped" %8s "peers" %10s "gap" %10s "shared" %10s "overlap"
            else di as txt "  " %-20s "dropped" %8s "peers" %10s "shared" %10s "overlap"
            di as txt "  {hline 60}"
            forvalues i = 1/`nf' {
                local v : word `i' of `flabels'
                local lab "`v'"
                if "`v'" == "covariates_only" local lab "path (factors only)"
                if "`v'" == "path_only" local lab "factors (path only)"
                if `hasgap' di as txt "  " %-20s abbrev("`lab'",20) as res %8.0f `F'[`i',2] %10.3g `F'[`i',1] %10.0f `F'[`i',4] %10.2f `F'[`i',3]
                else di as txt "  " %-20s abbrev("`lab'",20) as res %8.0f `F'[`i',2] %10.0f `F'[`i',4] %10.2f `F'[`i',3]
            }
            di as txt "  {hline 60}"
            di as txt "  overlap = Jaccard index of the new comparison set with the base set (1 = identical)"
        }
        if `nfb' > 0 di as txt "  (`nfb' drop-one run(s) skipped: no comparison group or no factor left)"
        di
    }
    if `n' > 0 return matrix loo = `L'
    if `nf' > 0 return matrix dropfactor = `F'
    return scalar n_failed = `nfa' + `nfb'
    return scalar gap_base = `basegap'
end


* =====================================================================
* Mata
* =====================================================================
mata:
mata set matastrict on

// effective sample size of a weight vector
real scalar _pp_ess(real colvector w)
{
    if (rows(w) == 0) return(0)
    return((sum(w))^2 / sum(w :^ 2))
}

// fill dvar with the distance of every candidate from the focal unit.
// samp (optional) names the rows whose covariance or SDs standardize the
// distance; without it the candidates plus the focal unit are used.
void _pp_distvar(string scalar vars, string scalar cand, string scalar focal,
                 string scalar dvar, string scalar type, string scalar wts,
                 | string scalar samp)
{
    real matrix X, S, Si, D, Z
    real rowvector f, sd, w
    real colvector d, idx
    real scalar p, j
    string rowvector vn
    string scalar dropped

    idx = selectindex(st_data(., cand) :== 1)
    // selectindex() of a 1 x 1 matrix with no hit is 1 x 0, not 0 x 1
    if (length(idx) == 0) return
    X = st_data(idx, vars)
    f = st_data(selectindex(st_data(., focal) :== 1), vars)
    f = f[1, .]
    p = cols(X)
    vn = tokens(vars)
    w = strtoreal(tokens(wts))
    if (cols(w) != p) w = J(1, p, 1)
    D = X :- f
    if (args() >= 7 & samp != "") Z = st_data(selectindex(st_data(., samp) :== 1), vars)
    else Z = X \ f
    dropped = ""
    if (type == "mahalanobis" & rows(Z) > p + 1) {
        S = variance(Z)
        Si = invsym(S)
        for (j = 1; j <= p; j++) if (Si[j, j] == 0) dropped = dropped + " " + vn[j]
        d = sqrt(rowsum((D * Si) :* D))
    }
    else {
        // tell the caller when a Mahalanobis request falls back
        if (type == "mahalanobis") st_global("PEERPICK_distfb",
            sprintf("%g units, %g factors", rows(Z), p))
        sd = sqrt(diagonal(variance(Z)))'
        for (j = 1; j <= p; j++) {
            if (sd[j] == 0 | sd[j] == .) {
                sd[j] = 1
                D[., j] = J(rows(D), 1, 0)
                dropped = dropped + " " + vn[j]
            }
        }
        d = sqrt(rowsum(((D :/ sd) :^ 2) :* w))
    }
    if (dropped != "") st_global("PEERPICK_colnote", st_global("PEERPICK_colnote") + dropped)
    st_store(idx, dvar, d)
}

// Euclidean distance on outcome-path columns, each z-scored over samp
// (or over the candidates plus the focal unit)
void _pp_pathdist(string scalar vars, string scalar cand, string scalar focal,
                  string scalar samp, real scalar growth, string scalar dvar)
{
    real matrix X, Z
    real rowvector f, sd
    real colvector idx
    real scalar j

    idx = selectindex(st_data(., cand) :== 1)
    if (length(idx) == 0) return
    X = st_data(idx, vars)
    f = st_data(selectindex(st_data(., focal) :== 1), vars)[1, .]
    if (samp != "") Z = st_data(selectindex(st_data(., samp) :== 1), vars)
    else Z = X \ f
    if (growth) {
        X = X :- X[., 1]
        f = f :- f[1]
        Z = Z :- Z[., 1]
    }
    sd = sqrt(diagonal(variance(Z)))'
    for (j = 1; j <= cols(sd); j++) if (sd[j] == 0 | sd[j] == .) sd[j] = 1
    st_store(idx, dvar, sqrt(rowsum(((X :- f) :/ sd) :^ 2)))
}

// entropy balancing on standardized factor differences
void _pp_ebal_run(string scalar vars, string scalar cand, string scalar focal,
                  string scalar gen, real scalar tol, real scalar maxit,
                  string scalar convname, string scalar imbname)
{
    real matrix X, D, H
    real rowvector f, sd
    real colvector idx, lam, u, pr, g, step, lamn, prn
    real scalar n, p, it, L, Ln, a, j, conv

    idx = selectindex(st_data(., cand) :== 1)
    X = st_data(idx, vars)
    f = st_data(selectindex(st_data(., focal) :== 1), vars)[1, .]
    n = rows(X); p = cols(X)
    sd = sqrt(diagonal(variance(X \ f)))'
    for (j = 1; j <= p; j++) if (sd[j] == 0 | sd[j] == .) sd[j] = 1
    D = (X :- f) :/ sd
    lam = J(p, 1, 0)
    conv = 0
    pr = J(n, 1, 1/n)
    for (it = 1; it <= maxit; it++) {
        u = -D * lam
        pr = exp(u :- max(u)); pr = pr / sum(pr)
        g = D' * pr                       // balance gap; want zero
        if (max(abs(g)) < tol) { conv = 1; break; }
        H = cross(D, pr, D) - g * g'
        step = invsym(H + 1e-10 * I(p)) * g
        L = log(sum(exp(u :- max(u)))) + max(u)
        a = 1
        for (j = 1; j <= 40; j++) {
            lamn = lam + a * step
            Ln = -D * lamn
            Ln = log(sum(exp(Ln :- max(Ln)))) + max(Ln)
            if (Ln < L) break
            a = a / 2
        }
        lam = lamn
    }
    u = -D * lam
    pr = exp(u :- max(u)); pr = pr / sum(pr)
    g = D' * pr
    st_store(idx, gen + "_w", pr)
    st_store(idx, gen + "_peer", J(n, 1, 1))
    st_store(idx, gen + "_dist", sqrt(rowsum(D :^ 2)))
    st_store(idx, gen + "_rank", invorder(order(-pr, 1)))
    st_numscalar(convname, conv)
    st_numscalar(imbname, max(abs(g)))
}

// trajectory distance over a pre window
void _pp_traj(string scalar id, string scalar time, string scalar y,
              string scalar cand, string scalar focal, real scalar p0, real scalar p1,
              real scalar growth, string scalar dvar, | string scalar samp)
{
    real matrix M, Z
    real colvector t, c, fo, u, yv, d, sel, sa, cu, rr
    string colvector ids, uid
    real scalar T, i, j, k, n
    real rowvector f, sd

    t = st_data(., time); c = st_data(., cand); fo = st_data(., focal); yv = st_data(., y)
    if (args() >= 10 & samp != "") sa = st_data(., samp)
    else sa = c :| fo
    if (st_isstrvar(id)) ids = st_sdata(., id)
    else ids = strofreal(st_data(., id), "%21.0g")
    sel = selectindex((sa :== 1 :| fo :== 1) :& t :>= p0 :& t :<= p1)
    uid = uniqrows(ids[sel])
    n = rows(uid); T = p1 - p0 + 1
    M = J(n, T, .)
    u = J(n, 1, 0)                        // 1 if focal
    cu = J(n, 1, 0)                       // 1 if a candidate
    for (k = 1; k <= rows(sel); k++) {
        i = sel[k]
        j = selectindex(uid :== ids[i])
        M[j, t[i] - p0 + 1] = yv[i]
        if (fo[i] == 1) u[j] = 1
        if (c[i] == 1) cu[j] = 1
    }
    if (growth) M = M :- M[., 1]
    // drop units with any missing period
    sel = selectindex(rowmissing(M) :== 0)
    M = M[sel, .]; uid = uid[sel]; u = u[sel]; cu = cu[sel]
    if (sum(u) == 0) {
        errprintf("the focal unit has no complete outcome path over %g-%g\n", p0, p1)
        exit(2000)
    }
    f = M[selectindex(u :== 1)[1], .]
    sd = sqrt(diagonal(variance(M)))'
    for (j = 1; j <= T; j++) if (sd[j] == 0 | sd[j] == .) sd[j] = 1
    Z = (M :- f) :/ sd
    d = sqrt(rowsum(Z :^ 2))
    // write back to every candidate row of each candidate unit
    for (j = 1; j <= rows(uid); j++) {
        if (u[j] == 1 | cu[j] == 0) continue
        rr = selectindex((ids :== uid[j]) :& (c :== 1))
        if (rows(rr) > 0) st_store(rr, dvar, J(rows(rr), 1, d[j]))
    }
}

// Lawson-Hanson nonnegative least squares
// Hadi (1992, 1994) multivariate outlier test, step for step as in Stata's
// hadimvo.ado 1.3.1 (which uses regress/predict hat values and sort); here
// the hat values are computed directly. Sets local _hrc: 0 ran, 2001 too few
// observations (N <= 3k+1), 399 collinear subset at (N+k+1)/2.
real scalar _pp_hmed(real colvector x)
{
    real colvector s
    real scalar n
    s = sort(x, 1)
    n = rows(s)
    if (mod(n, 2)) return(s[(n + 1)/2])
    return((s[n/2] + s[n/2 + 1])/2)
}

real scalar _pp_hrank(real matrix A)
{
    return(sum(diagonal(invsym(A'A)) :!= 0))
}

void _pp_hmaked(real matrix X, real colvector ord, real scalar r, real colvector D)
{
    real colvector rows
    real matrix Xc
    rows = ord[|1 \ r|]
    Xc = X :- mean(X[rows, .])
    D = rowsum((Xc * invsym(Xc[rows, .]' * Xc[rows, .])) :* Xc)
    ord = order((D, (1::rows(X))), (1, 2))
}

void _pp_hadi(string scalar vars, string scalar tv, real scalar p,
              string scalar fname, string scalar dname)
{
    real matrix X, Xc
    real colvector D, ord, keep, rows
    real rowvector C
    real scalar N, k, j, r, half, cf, chi2, pp

    st_local("_hrc", "0")
    X = st_data(., tokens(vars), tv)
    N = rows(X)
    pp = (p >= 1 ? p/100 : p)
    // variables regress would omit as collinear (or constant)
    Xc = X :- mean(X)
    keep = selectindex(diagonal(invsym(Xc' * Xc)) :!= 0)
    if (rows(keep) == 0) {
        st_local("_hrc", "399")
        return
    }
    X = X[., keep]
    k = cols(X)
    if (3*k + 1 >= N) {
        st_local("_hrc", "2001")
        return
    }
    // step 0: order by distance from the coordinatewise medians
    C = J(1, k, .)
    for (j = 1; j <= k; j++) C[j] = _pp_hmed(X[., j])
    Xc = X :- C
    D = rowsum((Xc * invsym(Xc' * Xc)) :* Xc)
    ord = order((D, (1::N)), (1, 2))
    half = floor((N + k + 1)/2)
    rows = ord[|1 \ half|]
    Xc = X :- mean(X[rows, .])
    D = rowsum((Xc * invsym(Xc[rows, .]' * Xc[rows, .])) :* Xc)
    ord = order((D, (1::N)), (1, 2))
    // step 1: a basic subset of k+1, expanded if it is singular
    r = k + 1
    while (_pp_hrank(Xc[ord[|1 \ r|], .]) != k) {
        r++
        if (r > half) {
            st_local("_hrc", "399")
            return
        }
    }
    // steps 2 and 3: grow the subset one unit at a time to (N+k+1)/2
    _pp_hmaked(X, ord, r, D)
    while (r < half) {
        r++
        _pp_hmaked(X, ord, r, D)
    }
    // step 4: keep growing while the next unit is inside the cutoff
    cf = (1 + 2/(N - 1 - 3*k) + (k + 1)/(N - k))^2
    _pp_hmaked(X, ord, r, D)
    D = (r - 1) * D / cf
    chi2 = invchi2tail(k, pp/N)
    while (D[ord[r + 1]] < chi2) {
        if (N == r + 1) break
        r++
        _pp_hmaked(X, ord, r, D)
        D = (r - 1) * D / cf
    }
    st_store(., fname, tv, D :>= chi2)
    st_store(., dname, tv, sqrt(D))
}

// BACON (Billor, Hadi, and Velleman 2000), step for step as in mvBACON of
// the R package robustX 1.2.8 with init.sel = "dUniMedian": order the units
// by Mahalanobis distance from the coordinatewise medians, start from the
// first m = min(4k, N/2) (more if that subset is singular), then repeat:
// mean and covariance of the subset, distances for every unit, and a new
// subset of the units inside c_npr * sqrt(chi2(k, 1 - p/N)), until the
// subset stops changing. Units outside the final subset are flagged.
void _pp_bacon(string scalar vars, string scalar tv, real scalar p,
               string scalar fname, string scalar dname)
{
    real matrix X, Xc, S
    real colvector D, ord, keep, sub, pre, rows
    real rowvector C
    real scalar N, k, j, m, h, r, lim, pp, steps

    st_local("_hrc", "0")
    X = st_data(., tokens(vars), tv)
    N = rows(X)
    pp = (p >= 1 ? p/100 : p)
    Xc = X :- mean(X)
    keep = selectindex(diagonal(invsym(Xc' * Xc)) :!= 0)
    if (rows(keep) == 0) {
        st_local("_hrc", "399")
        return
    }
    X = X[., keep]
    k = cols(X)
    if (3*k + 1 >= N) {
        st_local("_hrc", "2001")
        return
    }
    C = J(1, k, .)
    for (j = 1; j <= k; j++) C[j] = _pp_hmed(X[., j])
    Xc = X :- C
    S = invsym(variance(Xc))
    D = rowsum((Xc * S) :* Xc)
    ord = order((D, (1::N)), (1, 2))
    m = trunc(min((4*k, N*0.5)))
    if (m < 1) m = 1
    while (m < N & _pp_brank(X[ord[|1 \ m|], .]) < k) m++
    if (_pp_brank(X[ord[|1 \ m|], .]) < k) {
        st_local("_hrc", "399")
        return
    }
    sub = J(N, 1, 0)
    sub[ord[|1 \ m|]] = J(m, 1, 1)
    pre = J(N, 1, 0)
    h = (N + k + 1)/2
    steps = 1
    while (1) {
        r = sum(sub)
        rows = selectindex(sub)
        Xc = X :- mean(X[rows, .])
        S = invsym(variance(X[rows, .]))
        D = sqrt(rowsum((Xc * S) :* Xc))
        if (all(pre :== sub)) break
        pre = sub
        lim = (1 + (k + 1)/(N - k) + 2/(N - 1 - 3*k) + max((0, (h - r)/(h + r)))) *
              sqrt(invchi2tail(k, pp/N))
        sub = (D :< lim)
        steps++
        if (steps > 100) break
    }
    st_store(., fname, tv, !sub)
    st_store(., dname, tv, D)
}

real scalar _pp_brank(real matrix A)
{
    return(sum(diagonal(invsym(variance(A))) :!= 0))
}

real colvector _pp_nnls(real matrix A, real colvector b, real scalar tol, real scalar maxit)
{
    real scalar n, it, j, jmax, alpha, inner
    real colvector x, w, s, P, idx, ratio
    real matrix Ap

    n = cols(A)
    x = J(n, 1, 0); P = J(n, 1, 0)
    w = A' * (b - A * x)
    it = 0
    while (it++ < maxit) {
        idx = selectindex(P :== 0)
        if (rows(idx) == 0) break
        if (max(w[idx]) <= tol) break
        jmax = idx[selectindex(w[idx] :== max(w[idx]))[1]]
        P[jmax] = 1
        inner = 0
        while (inner++ < maxit) {
            idx = selectindex(P :== 1)
            Ap = A[., idx]
            s = J(n, 1, 0)
            s[idx] = qrsolve(Ap, b)
            if (min(s[idx]) > 0) break
            // step back toward x until a variable hits zero
            ratio = J(n, 1, .)
            for (j = 1; j <= rows(idx); j++) {
                if (s[idx[j]] <= 0) ratio[idx[j]] = x[idx[j]] / (x[idx[j]] - s[idx[j]])
            }
            alpha = min(ratio)
            x = x + alpha * (s - x)
            for (j = 1; j <= n; j++) if (P[j] == 1 & x[j] <= tol) { P[j] = 0; x[j] = 0; }
        }
        x = s
        w = A' * (b - A * x)
    }
    return(x)
}

// synthetic control: weights on donors fitted to the pre-period outcome path
void _pp_synth_run(string scalar id, string scalar time, string scalar y, string scalar vars,
                   string scalar cand, string scalar focal, real scalar p0, real scalar p1,
                   real scalar q0, real scalar q1, string scalar gen, real scalar tol,
                   real scalar maxit, string scalar rmspename, string scalar pathname)
{
    real matrix M, A, path
    real colvector t, c, fo, yv, u, sel, w, b, rows_, idxu
    string colvector ids, uid
    real scalar T, n, i, j, k, v, tt, nd, big, scale
    real rowvector f

    t = st_data(., time); c = st_data(., cand); fo = st_data(., focal); yv = st_data(., y)
    if (st_isstrvar(id)) ids = st_sdata(., id)
    else ids = strofreal(st_data(., id), "%21.0g")
    sel = selectindex((c :== 1 :| fo :== 1) :& t :>= p0 :& t :<= q1)
    uid = uniqrows(ids[sel])
    n = rows(uid); T = q1 - p0 + 1
    M = J(n, T, .); u = J(n, 1, 0)
    for (k = 1; k <= rows(sel); k++) {
        i = sel[k]
        j = selectindex(uid :== ids[i])
        M[j, t[i] - p0 + 1] = yv[i]
        if (fo[i] == 1) u[j] = 1
    }
    // pre-period block must be complete
    sel = selectindex(rowmissing(M[., 1..(p1 - p0 + 1)]) :== 0)
    M = M[sel, .]; uid = uid[sel]; u = u[sel]
    if (sum(u) == 0) {
        errprintf("the focal unit has no complete outcome path over %g-%g\n", p0, p1)
        exit(2000)
    }
    idxu = selectindex(u :== 1)
    f = M[idxu[1], .]
    sel = selectindex(u :== 0)
    A = M[sel, 1..(p1 - p0 + 1)]'           // T_pre x donors
    b = f[1..(p1 - p0 + 1)]'
    nd = cols(A)
    // sum-to-one through an augmented row with a large weight
    scale = max(abs(b)); if (scale == 0 | scale == .) scale = 1
    big = 1000 * scale
    w = _pp_nnls(A \ J(1, nd, big), b \ big, tol, maxit)
    if (sum(w) > 0) w = w / sum(w)
    // write back
    for (j = 1; j <= nd; j++) {
        rows_ = selectindex((ids :== uid[sel[j]]) :& (c :== 1))
        st_store(rows_, gen + "_w", J(rows(rows_), 1, w[j]))
        st_store(rows_, gen + "_peer", J(rows(rows_), 1, w[j] > 1e-8))
        st_store(rows_, gen + "_dist", J(rows(rows_), 1, sqrt(mean((A[., j] - b) :^ 2))))
    }
    // rank by weight among positive donors
    rows_ = order(-w, 1)
    k = 0
    for (j = 1; j <= nd; j++) {
        v = rows_[j]
        if (w[v] > 1e-8) {
            k++
            idxu = selectindex((ids :== uid[sel[v]]) :& (c :== 1))
            st_store(idxu, gen + "_rank", J(rows(idxu), 1, k))
        }
    }
    // path: time, focal, synthetic, gap (missing periods stay missing)
    path = J(T, 4, .)
    for (tt = 1; tt <= T; tt++) {
        path[tt, 1] = p0 + tt - 1
        path[tt, 2] = f[tt]
        if (!anyof(M[sel, tt], .)) path[tt, 3] = (M[sel, tt]' * w)
        path[tt, 4] = path[tt, 2] - path[tt, 3]
    }
    st_matrix(pathname, path)
    st_matrixcolstripe(pathname, (J(4, 1, ""), ("time" \ "focal" \ "synthetic" \ "gap")))
    st_numscalar(rmspename, sqrt(mean(path[1..(p1 - p0 + 1), 4] :^ 2)))
}

void _pp_postgap(string scalar P, real scalar p1, string scalar gname, string scalar rname)
{
    real matrix M
    real colvector g
    M = st_matrix(P)
    g = select(M[., 4], (M[., 1] :> p1) :& (M[., 4] :< .))
    if (rows(g) == 0) {
        st_numscalar(gname, .)
        st_numscalar(rname, .)
        return
    }
    st_numscalar(gname, mean(g))
    st_numscalar(rname, sqrt(mean(g :^ 2)))
}

void _pp_placebo_stats(string scalar P, real scalar g, string scalar out)
{
    real matrix M
    real scalar share, pct
    M = st_matrix(P)
    share = mean(abs(M[., 1]) :>= abs(g))
    pct = mean(M[., 1] :<= g)
    st_matrix(out, (share, pct))
}
end
