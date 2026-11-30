*! Version 0.2.1 30Nov2026
*! ivfereg: IV (2SLS/LIML/GMM) with high-dimensional fixed effects, absorbed by
*!          fereg's native solver, with ivreg2's full diagnostics, a reported
*!          constant term, and both stages saved as estimates.

program define ivfereg, eclass
    version 15

    if replay() {
        if `"`e(cmd)'"' != "ivfereg" error 301
        Display
        exit
    }

    Estimate `0'
    Display
end


* ---------------------------------------------------------------------------
* Estimate
* ---------------------------------------------------------------------------
program define Estimate, eclass
    local cmdline `"ivfereg `0'"'

    syntax anything(equalok) [if] [in] [aw fw pw/] , ///
        Absorb(string)                                  ///
        [                                               ///
        FIRST                                           ///
        STOre(name)                                     ///
        Format(string)                                  ///
        NOSUMmary                                       ///
        CLuster(string)                                 ///
        Robust                                          ///
        SMall                                           ///
        VCE(string)                                     ///
        BW(string)                                      ///
        KERnel(string)                                  ///
        PARTIAL(string)                                 ///
        NOCONstant                                      ///
        KEEPSINgletons                                  ///
        RESiduals(name)                                 ///
        TOLerance(string)                               ///
        ITERate(string)                                 ///
        SOLver(string)                                  ///
        PREConditioner(string)                          ///
        THReads(string)                                 ///
        DOF(string)                                     ///
        TIMEit                                          ///
        * ]

    * ---------------------------------------------------------------- guards
    * _cons is partialled out together with the fixed effects anyway
    local partial : subinstr local partial "_cons" "", all word

    if `"`vce'"' != "" {
        if `"`cluster'`robust'"' != "" {
            di as err "vce() may not be combined with robust or cluster()"
            exit 198
        }
        gettoken vcetype vcerest : vce
        local vcetype = lower(`"`vcetype'"')
        if "`vcetype'" == "robust" {
            local robust robust
        }
        else if inlist("`vcetype'", "cl", "clu", "clus", "clust", "cluste", "cluster") {
            local cluster `vcerest'
        }
        else if inlist("`vcetype'", "unadjusted", "ols") {
            * nothing to do
        }
        else {
            di as err "vce(`vce') is not supported; use robust, cluster(), or unadjusted"
            exit 198
        }
    }

    if `"`residuals'"' != "" confirm new variable `residuals'

    if `"`format'"' == "" local format "%10.4f"
    confirm format `format'

    * ------------------------------------------------------- parse the model
    local input `"`anything'"'
    local p1 = strpos(`"`input'"', "(")
    local p2 = strpos(`"`input'"', ")")
    if `p1' == 0 | `p2' == 0 | `p2' < `p1' {
        di as err "you must specify the endogenous regressors and their instruments"
        di as err "  as (endog = instruments)"
        exit 198
    }

    local pre  = trim(substr(`"`input'"', 1, `p1' - 1))
    local ivin = trim(substr(`"`input'"', `p1' + 1, `p2' - `p1' - 1))
    local post = trim(substr(`"`input'"', `p2' + 1, .))

    local peq = strpos(`"`ivin'"', "=")
    if `peq' == 0 {
        di as err "(endog = instruments) requires an equals sign"
        exit 198
    }
    local endo = trim(substr(`"`ivin'"', 1, `peq' - 1))
    local exex = trim(substr(`"`ivin'"', `peq' + 1, .))

    gettoken depvar preexog : pre
    local inexog = trim(itrim(`"`preexog' `post'"'))

    if "`depvar'" == "" {
        di as err "no dependent variable specified"
        exit 198
    }
    if "`endo'" == "" {
        di as err "no endogenous regressor specified"
        exit 198
    }
    if "`exex'" == "" {
        di as err "no excluded instrument specified"
        exit 198
    }

    marksample touse
    capture fvrevar `depvar' `endo' `exex' `inexog' `partial', list
    if _rc {
        di as err "invalid variable list"
        fvrevar `depvar' `endo' `exex' `inexog' `partial', list
    }
    markout `touse' `r(varlist)'
    if `"`cluster'"' != "" markout `touse' `cluster', strok

    * ------------------------------------- expand factor-variable / ts terms
    * Every term is expanded the way ivreghdfe does it (fvexpand on the
    * sample, then fvrevar term by term).  Base and empty levels get no
    * variable ("."): they are reported as zero columns, as in ivreghdfe.
    *   <grp>   : expanded names, as displayed
    *   <grp>_r : the matching plain variable, or "." for a base level
    *   <grp>_o : the name an omitted (collinear) column gets, e.g. 2o.race
    foreach grp in depvar endo exex inexog partial {
        local terms `"``grp''"'
        local `grp'
        local `grp'_r
        local `grp'_o
        foreach term of local terms {
            fvexpand `term' if `touse'
            local ex `r(varlist)'
            foreach t of local ex {
                IsBase `t'
                if r(isbase) {
                    * Stata names a base-level interaction 1b.f#co.x
                    if strpos("`t'", "#") {
                        local t = ustrregexra("`t'", "(^|#)c\.", "$1co.")
                    }
                    local `grp'   ``grp'' `t'
                    local `grp'_r ``grp'_r' .
                    local `grp'_o ``grp'_o' .
                    continue
                }
                fvrevar `t'
                local rv `r(varlist)'
                OmitName `t'
                local `grp'   ``grp'' `t'
                local `grp'_r ``grp'_r' `rv'
                local `grp'_o ``grp'_o' `r(name)'
            }
        }
    }
    if `: word count `depvar'' != 1 | "`depvar_r'" == "." {
        di as err "the dependent variable must be a single variable"
        exit 198
    }
    foreach grp in endo exex {
        local live : subinstr local `grp'_r "." "", all word
        if trim("`live'") == "" {
            di as err "no usable " cond("`grp'" == "endo", "endogenous regressor", "excluded instrument")
            exit 198
        }
    }

    * partial() terms must be exogenous regressors; they are taken from inexog
    local partial_ix
    foreach t of local partial {
        local ix : list posof "`t'" in inexog
        if `ix' == 0 {
            di as err "partial(): {bf:`t'} is not among the exogenous regressors"
            exit 198
        }
        local rv : word `ix' of `inexog_r'
        if "`rv'" != "." local partial_ix `partial_ix' `ix'
    }
    local partial_ix : list uniq partial_ix
    local npartial : word count `partial_ix'

    local live
    foreach v in `depvar_r' `endo_r' `exex_r' `inexog_r' {
        if "`v'" != "." local live `live' `v'
    }
    markout `touse' `live'

    * -------------------------------------------------------- option bundles
    local wt
    local swt
    if "`weight'" != "" {
        local wt "[`weight'=`exp']"
        local sweight = cond("`weight'" == "pweight", "aweight", "`weight'")
        local swt "[`sweight'=`exp']"
    }

    * vce options in ivreg2 spelling ...
    local vceopt
    if "`robust'"    != "" local vceopt `vceopt' robust
    if `"`cluster'"' != "" local vceopt `vceopt' cluster(`cluster')

    * ... and in fereg spelling
    local fevce
    if `"`cluster'"' != ""      local fevce vce(cluster `cluster')
    else if "`robust'" != ""    local fevce vce(robust)
    else if `"`bw'`kernel'"' != "" {
        * fereg cannot do HAC; the first stage falls back to robust
        local fevce vce(robust)
        di as txt "note: fereg does not support bw()/kernel(); the reported first stage"
        di as txt "      uses vce(robust). The second stage is unaffected."
    }

    * fereg options repeated on every absorption call.  The tighter default
    * tolerance keeps the slopes in agreement with ivreghdfe well below display
    * precision and keeps the constant-term calibration below stable.
    if `"`tolerance'"' == "" local tolerance 1e-10
    local feopts tolerance(`tolerance')
    foreach o in iterate solver preconditioner threads dof {
        if `"``o''"' != "" local feopts `feopts' `o'(``o'')
    }
    if "`keepsingletons'" != "" local feopts `feopts' keepsingletons

    * ivreg2 options for the reference run (ivreghdfe forces small with absorb)
    local ivopts `vceopt' `options'
    if `"`bw'"'     != "" local ivopts `ivopts' bw(`bw')
    if `"`kernel'"' != "" local ivopts `ivopts' kernel(`kernel')

    local ttot = clock(c(current_time), "hms")
    timer clear 91
    timer on 91

    * -------------------------------------------------- absorb fixed effects
    * Each variable is residualised on the fixed effects with fereg.  The first
    * call carries the full sample, the weights and the cluster variables:
    * it fixes e(sample) after singleton removal, and its absorbed degrees of
    * freedom account for fixed effects nested inside the clusters, exactly as
    * reghdfe (and hence ivreghdfe) counts them.  Later calls run on that final
    * sample, where no further singletons can appear.
    tempvar esample
    local ii 0
    local tmpall
    local dispall
    local means
    local omitall
    foreach grp in depvar endo inexog exex {
        local dm_`grp'
        * demeaned tempvar for every expanded term, "." for base levels
        local fl_`grp'
        local nv : word count ``grp'_r'
        forvalues t = 1/`nv' {
            local v  : word `t' of ``grp'_r'
            local vn : word `t' of ``grp''
            if "`v'" == "." {
                local fl_`grp' `fl_`grp'' .
                continue
            }
            local ++ii
            tempvar d`ii'
            if `ii' == 1 {
                capture quietly fereg `v' if `touse' `wt', absorb(`absorb') `fevce' `feopts' residuals(`d`ii'')
                if _rc {
                    di as err "fereg failed while absorbing the fixed effects from `vn'"
                    exit _rc
                }
                qui gen byte `esample' = e(sample)
                local N = e(N)
                foreach s in df_a df_a_initial df_a_redundant df_a_nested N_hdfe ///
                             N_hdfe_extended drop_singletons num_singletons N_full {
                    tempname F_`s'
                    scalar `F_`s'' = e(`s')
                }
                local F_absvars          `"`e(absvars)'"'
                local F_extended_absvars `"`e(extended_absvars)'"'
                local F_dofmethod        `"`e(dofmethod)'"'
                local F_version          `"`e(fereg_version)'"'
            }
            else {
                capture quietly fereg `v' if `esample' `wt', absorb(`absorb') `feopts' residuals(`d`ii'')
                if _rc {
                    di as err "fereg failed while absorbing the fixed effects from `vn'"
                    exit _rc
                }
                if e(N) != `N' {
                    di as err "absorbing `vn' changed the estimation sample (`=e(N)' vs `N')"
                    exit 498
                }
            }
            qui count if `esample' & missing(`d`ii'')
            if r(N) > 0 {
                di as err "absorbing `vn' left `r(N)' missing values inside e(sample)"
                exit 498
            }
            * a regressor fully explained by the fixed effects leaves solver
            * noise behind; zero it so that ivreg2 drops it as collinear
            * instead of estimating a coefficient on rounding error
            qui summarize `v' if `esample' `swt'
            local sdv = r(sd)
            local mv  = r(mean)
            qui summarize `d`ii'' if `esample' `swt'
            if r(sd) <= 1e-9 * max(`sdv', abs(`mv'), 1e-300) {
                qui replace `d`ii'' = 0 if `esample'
                * keep it a zero column in the augmented run too, so that it
                * cannot compete with the constant for the collinearity drop
                local mv 0
            }
            local means `means' `mv'
            local dm_`grp' `dm_`grp'' `d`ii''
            local fl_`grp' `fl_`grp'' `d`ii''
            local tmpall  `tmpall'  `d`ii''
            local dispall `dispall' `vn'
            local on : word `t' of ``grp'_o'
            local omitall `omitall' `on'
        }
    }

    * plain-variable names for the first stage, and their display names
    local rawall
    local rawdisp
    local rawomit
    foreach grp in endo exex inexog {
        local nv : word count ``grp'_r'
        forvalues t = 1/`nv' {
            local v : word `t' of ``grp'_r'
            if "`v'" == "." continue
            local rawall  `rawall'  `v'
            local rawdisp `rawdisp' `: word `t' of ``grp'''
            local rawomit `rawomit' `: word `t' of ``grp'_o''
        }
    }
    timer off 91

    * partialled-out regressors (demeaned) and the coefficient layout of the
    * second stage: endogenous, then exogenous regressors not partialled out
    local dm_partial
    local b_disp `endo'
    local b_tmp  `fl_endo'
    local nin : word count `inexog'
    forvalues t = 1/`nin' {
        local tn : word `t' of `inexog'
        local tv : word `t' of `fl_inexog'
        if `: list t in partial_ix' {
            local dm_partial `dm_partial' `tv'
            continue
        }
        * a base level of a partialled factor is not reported either
        if "`tv'" == "." & `: list tn in partial' continue
        local b_disp `b_disp' `tn'
        local b_tmp  `b_tmp'  `tv'
    }
    local partialopt
    if `npartial' local partialopt partial(`dm_partial')

    * ivreghdfe uses the absorbed dof as the small-sample adjustment, and 1 when
    * every fixed effect is nested inside the clusters
    local sdm = `F_df_a'
    if `sdm' == 0 local sdm 1

    timer clear 92
    timer on 92

    * ----------------------------------------------------- reference IV run
    * ivreg2 on the within-transformed data, with the constant suppressed and
    * the small-sample correction applied, is exactly what ivreghdfe does
    * internally after its own partialling out.  partial() is handed through:
    * ivreg2 then adds the partialled regressors to the dof adjustment itself.
    qui ivreg2 `dm_depvar' `dm_inexog' (`dm_endo' = `dm_exex') if `esample' `wt', ///
        noconstant small sdofminus(`sdm') `partialopt' `ivopts' nooutput

    if `"`residuals'"' != "" {
        qui predict double `residuals' if `esample', residuals
        label variable `residuals' "ivfereg residuals"
    }

    * kept in the tempvar namespace until the final assembly
    tempname bref Vref
    matrix `bref' = e(b)
    matrix `Vref' = e(V)

    local ref_df_r = e(df_r)
    local ref_insts `e(insts)'
    * the augmented run only supplies the _cons row: skip the identification
    * statistics there and, when the reference run found nothing collinear or
    * duplicated, the collinearity checks as well (about 3x faster)
    local augfast noid
    if `"`e(collin)'`e(dups)'"' == "" local augfast noid nocollin
    local ref_N    = e(N)

    * harvest every e() result so it can be restored after ereturn post
    local drop_s "df_r"
    local drop_m "cmd cmdline depvar properties predict"
    local drop_x "b V"
    local eslist : e(scalars)
    local emlist : e(macros)
    local exlist : e(matrices)
    local eslist : list eslist - drop_s
    local emlist : list emlist - drop_m
    local exlist : list exlist - drop_x

    foreach s of local eslist {
        tempname S_`s'
        scalar `S_`s'' = e(`s')
    }
    foreach m of local emlist {
        local val `"`e(`m')'"'
        MapText `"`val'"', from(`tmpall') to(`dispall') omit(`omitall')
        local M_`m' `"`r(text)'"'
    }
    foreach x of local exlist {
        tempname X_`x'
        matrix `X_`x'' = e(`x')
        MapMatrix `X_`x'', from(`tmpall') to(`dispall') omit(`omitall')
    }

    * ivreghdfe books the absorbed dof as partialled-out regressors; ivreg2 run
    * through sdofminus() counts them in df_m instead
    capture scalar `S_df_m' = `S_df_m' - `sdm'
    capture scalar `S_partial_ct' = `S_partial_ct' + `sdm'
    if _rc {
        tempname S_partial_ct
        scalar `S_partial_ct' = `sdm'
        local eslist `eslist' partial_ct
    }
    capture scalar `S_partialcons' = `sdm'
    if _rc {
        tempname S_partialcons
        scalar `S_partialcons' = `sdm'
        local eslist `eslist' partialcons
    }

    * ------------------------------------------------------- first stage(s)
    * Run on the plain variables (fereg does not take every factor-variable /
    * time-series combination), then renamed to what the user typed.  The
    * partialled-out regressors stay in: a first stage is a plain regression.
    local qui1 = cond("`first'" == "", "qui", "")
    local nendo : word count `endo'
    local nexex : word count `exex'
    local fsrhs
    foreach v in `exex_r' `inexog_r' {
        if "`v'" != "." local fsrhs `fsrhs' `v'
    }

    tempname fsb fsp fb fV
    matrix `fsb' = J(`nendo', `nexex', .)
    matrix `fsp' = J(`nendo', `nexex', .)

    local fsstored
    local jfs 0
    forvalues j = 1/`nendo' {
        local ev  : word `j' of `endo'
        local evr : word `j' of `endo_r'
        if "`evr'" == "." continue
        local ++jfs
        qui fereg `evr' `fsrhs' if `esample' `wt', absorb(`absorb') `fevce' `feopts'

        matrix `fb' = e(b)
        matrix `fV' = e(V)
        MapMatrix `fb', from(`rawall') to(`rawdisp') omit(`rawomit')
        MapMatrix `fV', from(`rawall') to(`rawdisp') omit(`rawomit')
        capture ereturn repost b = `fb' V = `fV', rename
        ereturn local depvar "`ev'"
        if "`first'" != "" {
            di as txt _n "{hline 78}"
            di as res "First stage: `ev'"
            di as txt "{hline 78}"
            ereturn display
        }

        matrix `fb' = e(b)
        matrix `fV' = e(V)
        forvalues i = 1/`nexex' {
            local zn : word `i' of `exex'
            local zr : word `i' of `exex_r'
            if "`zr'" == "." continue
            local c = colnumb(`fb', "`zn'")
            if `c' < . {
                local bb = `fb'[1, `c']
                local se = sqrt(`fV'[`c', `c'])
                matrix `fsb'[`j', `i'] = `bb'
                if `se' > 0 & `se' < . {
                    if e(df_r) < . matrix `fsp'[`j', `i'] = 2 * ttail(e(df_r), abs(`bb' / `se'))
                    else           matrix `fsp'[`j', `i'] = 2 * normal(-abs(`bb' / `se'))
                }
            }
        }

        if "`store'" != "" {
            local fsname = cond(`nendo' == 1, "`store'_first", "`store'_first`jfs'")
            capture estimates drop `fsname'
            estimates store `fsname'
            local fsstored `fsstored' `fsname'
        }
    }
    * cosmetic only -- some names can be rejected as matrix stripes
    capture matrix rownames `fsb' = `endo'
    capture matrix colnames `fsb' = `exex'
    capture matrix rownames `fsp' = `endo'
    capture matrix colnames `fsp' = `exex'

    * ------------------------------------------- augmented second stage run
    tempname b V
    local smallfac 1
    local worstb 0
    local spread 0

    local consfail 0
    local hascons = ("`noconstant'" == "")
    if `hascons' & `npartial' {
        * ivreg2 partials the constant out together with partial(); ivreghdfe
        * reports no constant either
        local hascons 0
        di as txt "note: with partial(), _cons is partialled out and not reported (as in ivreghdfe)"
    }
    * Direct constant: for plain IV with an unadjusted, robust or clustered
    * VCE the augmented regression need not be run.  Its _cons equals
    * ybar - xbar'b and its sandwich is computed in Mata from the reference
    * residuals; the result goes through the same verification as the
    * augmented run, and anything else falls back to that run.
    local cons_direct 0
    if `hascons' & `"`options'`bw'`kernel'"' == "" {
        local cvk = cond(`"`cluster'"' != "", 2, cond("`robust'" != "", 1, 0))
        local wv
        local wty 0
        if "`weight'" != "" {
            tempvar wv
            qui gen double `wv' = `exp' if `esample'
            local wty = cond("`weight'" == "fweight", 2, 1)
        }
        local clv
        local cls
        if `cvk' == 2 {
            local ncl : word count `cluster'
            if `ncl' > 2 local cvk -1
            else {
                * numeric cluster variables go to Mata as they are; a
                * string one is first mapped to integer codes
                foreach c of local cluster {
                    capture confirm numeric variable `c'
                    if _rc {
                        tempvar cg
                        qui egen long `cg' = group(`c') if `esample'
                        local clv `clv' `cg'
                    }
                    else local clv `clv' `c'
                }
            }
        }
        if `cvk' >= 0 {
            local cons_spread .
            capture mata: _ivfereg_cons("`esample'", "`dm_depvar'", "`bref'", "`Vref'", ///
                "`ref_insts'", "`tmpall'", "`means'", "`wv'", `wty', `cvk', ///
                "`clv'", "`cls'", "`b'", "`V'")
            if !_rc & `cons_spread' < 1e-6 local cons_direct 1
        }
    }

    if `hascons' & !`cons_direct' {
        * Add the sample means back to the within-transformed variables so that
        * the intercept is identified again.  This is reghdfe's "regression
        * through the means" convention; by FWL it leaves slopes and residuals
        * untouched.
        local k0 : word count `tmpall'
        forvalues t = 1/`k0' {
            local dv : word `t' of `tmpall'
            local mv : word `t' of `means'
            if `mv' != 0 qui replace `dv' = `dv' + `mv' if `esample'
        }

        * nooutput skips ivreg2's display block.  When an absorbed fixed effect
        * is nested inside the cluster variable the added constant column has a
        * zero score within every cluster, and ivreg2 warns that the moment
        * covariance matrix is rank deficient.  That warning only concerns its
        * own J statistic, which is taken from the reference run instead.
        capture quietly ivreg2 `dm_depvar' `dm_inexog' (`dm_endo' = `dm_exex') ///
                   if `esample' `wt', `ivopts' `augfast' nooutput
        if _rc {
            * efficient GMM cannot invert the moment covariance once the added
            * constant has a zero score in every cluster (a fixed effect nested
            * in the clusters); ivreghdfe2 stops here, ivfereg drops _cons
            local consfail 1
            local hascons 0
            di as txt "note: the constant cannot be identified with this estimator and vce;"
            di as txt "      results are reported without _cons (as ivreghdfe does)"
        }
    }

    if !`hascons' {
        matrix `b' = `bref'
        matrix `V' = `Vref'
    }
    else {
        if !`cons_direct' {
            matrix `b' = e(b)
            matrix `V' = e(V)
        }

        * locate every augmented coefficient in the reference run
        StripNames `bref'
        local refn `r(names)'
        StripNames `b'
        local augn `r(names)'
        local refidx
        foreach nm of local augn {
            if "`nm'" == "_cons" {
                local refidx `refidx' 0
                continue
            }
            local jx : list posof "`nm'" in refn
            if `jx' == 0 {
                di as err "internal error: coefficient `nm' is absent from the reference estimates"
                exit 498
            }
            local refidx `refidx' `jx'
        }

        * ------------------------------------------------------- verification
        * The augmented run must reproduce the reference slopes, and its unscaled
        * variances must differ from the reference ones by a single common
        * scalar -- that scalar is the small-sample correction.
        local k = colsof(`b')
        local fmin = .
        local fmax = 0
        local nchk 0
        local badb ""
        forvalues i = 1/`k' {
            local j : word `i' of `refidx'
            if `j' == 0 continue
            local nm : word `i' of `augn'
            local ix : list posof "`nm'" in tmpall
            if `ix' local nm : word `ix' of `dispall'

            local a1 = `b'[1, `i']
            local a2 = `bref'[1, `j']
            local rd = abs(`a1' - `a2') / max(1, abs(`a2'))
            if `rd' > `worstb' local worstb = `rd'
            if `rd' > 1e-5 local badb `badb' `nm'

            local v1 = `V'[`i', `i']
            local v2 = `Vref'[`j', `j']
            if `v1' > 0 & `v1' < . & `v2' > 0 & `v2' < . {
                local r = `v2' / `v1'
                if `r' < `fmin' local fmin = `r'
                if `r' > `fmax' local fmax = `r'
                local ++nchk
            }
        }

        if "`badb'" != "" {
            di as err "verification failed: the augmented second stage does not reproduce"
            di as err "  the reference point estimates for:`badb'"
            di as err "  worst relative difference = " %12.4e `worstb'
            exit 498
        }
        if `nchk' == 0 {
            di as err "verification failed: no usable variance to calibrate against"
            exit 498
        }

        local smallfac = (`fmin' + `fmax') / 2
        if `smallfac' <= 0 | `smallfac' >= . {
            di as err "verification failed: implausible small-sample factor `smallfac'"
            exit 498
        }
        * floating-point noise from the conditioning of the meat matrix; a
        * structurally wrong VCE shows a spread of order 0.1-1
        local spread = (`fmax' - `fmin') / `smallfac'
        if `spread' > 1e-4 {
            di as err "verification failed: the variance ratio against the reference run is"
            di as err "  not constant across coefficients (min = " %18.12g `fmin' ///
                      ", max = " %18.12g `fmax' ")"
            exit 498
        }
        if `spread' > 1e-6 {
            di as txt "note: the variance ratio against the reference run varies by " %7.1e `spread' _n ///
                      "      (ill-conditioned VCE; affects only the _cons row)"
        }

        matrix `V' = `V' * `smallfac'

        * adopt the reference slope block verbatim
        forvalues i = 1/`k' {
            local ji : word `i' of `refidx'
            if `ji' == 0 continue
            matrix `b'[1, `i'] = `bref'[1, `ji']
            forvalues c = 1/`k' {
                local jc : word `c' of `refidx'
                if `jc' == 0 continue
                matrix `V'[`i', `c'] = `Vref'[`ji', `jc']
            }
        }
    }

    * ------------------------------------------------ final coefficient layout
    * ivreghdfe's order: endogenous, exogenous (not partialled), _cons.  Base
    * levels of factor variables come back as zero columns; regressors that
    * ivreg2 dropped as collinear keep their omitted name (e.g. 2o.race).
    StripNames `b'
    local srcn `r(names)'
    local srco `r(omit)'
    local tgt  `b_tmp'
    local tgtd `b_disp'
    if `hascons' {
        local tgt  `tgt' _cons
        local tgtd `tgtd' _cons
    }
    local idx
    local names
    local nt : word count `tgt'
    forvalues t = 1/`nt' {
        local tv : word `t' of `tgt'
        local td : word `t' of `tgtd'
        if "`tv'" == "." {
            local idx   `idx' 0
            local names `names' `td'
            continue
        }
        local ix : list posof "`tv'" in srcn
        local om 1
        if `ix' local om : word `ix' of `srco'
        if `om' {
            local io : list posof "`tv'" in tmpall
            local td : word `io' of `omitall'
        }
        local idx   `idx' `ix'
        local names `names' `td'
    }
    mata: _ivfereg_select("`b'", "`V'", "`idx'")
    matrix colnames `b' = `names'
    matrix colnames `V' = `names'
    matrix rownames `V' = `names'
    timer off 92

    * ------------------------------------------------------------ post it all
    local dofopt
    if `ref_df_r' < . local dofopt "dof(`ref_df_r')"

    ereturn post `b' `V', esample(`esample') depname(`depvar') obs(`ref_N') `dofopt'

    foreach s of local eslist {
        ereturn scalar `s' = `S_`s''
    }
    foreach m of local emlist {
        ereturn local `m' `"`M_`m''"'
    }
    foreach x of local exlist {
        ereturn matrix `x' = `X_`x''
    }

    * absorbed fixed-effect metadata, as reghdfe / ivreghdfe report it
    foreach s in df_a df_a_initial df_a_redundant df_a_nested N_hdfe ///
                 N_hdfe_extended drop_singletons num_singletons N_full {
        ereturn scalar `s' = `F_`s''
    }
    ereturn local absvars          `"`F_absvars'"'
    ereturn local extended_absvars `"`F_extended_absvars'"'
    ereturn local dofmethod        `"`F_dofmethod'"'
    ereturn local fereg_version    `"`F_version'"'
    if `hascons' ereturn local consmethod = cond(`cons_direct', "direct", "augmented")

    ereturn scalar rklm     = e(idstat)
    ereturn scalar rklmp    = e(idp)
    ereturn scalar hansenj  = e(j)
    ereturn scalar hansenjp = e(jp)

    ereturn scalar df_r_ref = `ref_df_r'
    ereturn scalar smallfac = `smallfac'
    ereturn scalar chk_b    = `worstb'
    ereturn scalar chk_v    = `spread'
    ereturn scalar sdofminus_hdfe = `sdm'
    ereturn matrix fsb = `fsb'
    ereturn matrix fsp = `fsp'

    qui timer list 91
    ereturn scalar time_absorb = r(t91)
    qui timer list 92
    ereturn scalar time_iv = r(t92)

    ereturn local endovars   "`endo'"
    ereturn local exexvars   "`exex'"
    ereturn local inexogvars "`inexog'"
    ereturn local absvarlist `"`absorb'"'
    ereturn local fsstored   "`fsstored'"
    ereturn local dispfmt    "`format'"
    ereturn local nosummary  "`nosummary'"
    ereturn local cmdline    `"`cmdline'"'
    ereturn local cmd        "ivfereg"

    if "`timeit'" != "" {
        di as txt "ivfereg timing: absorb " as res %8.2f e(time_absorb) ///
           as txt " s, IV and first stage " as res %8.2f e(time_iv) as txt " s"
    }

    if "`store'" != "" {
        ereturn local ssstored "`store'_second"
        capture estimates drop `store'_second
        estimates store `store'_second
    }
end


* ---------------------------------------------------------------------------
* MapText / MapMatrix: rename the internal variables back to the user's names
*   word by word; "o.<tmp>" (dropped as collinear) becomes the omitted form
*   of the display name, e.g. 2o.race, co.age#co.age, oL.hours
* ---------------------------------------------------------------------------
program define MapText, rclass
    syntax anything(everything) , [from(string) to(string) omit(string)]
    local text `anything'
    * only word lists carry internal names; leave titles and the like alone
    local hit 0
    foreach f of local from {
        if strpos(`"`text'"', "`f'") local hit 1
        if `hit' continue, break
    }
    if !`hit' {
        return local text `"`text'"'
        exit
    }
    local out
    foreach w of local text {
        local eq
        local core `"`w'"'
        local pc = strrpos(`"`core'"', ":")
        if `pc' {
            local eq   = substr(`"`core'"', 1, `pc')
            local core = substr(`"`core'"', `pc' + 1, .)
        }
        local om 0
        if substr(`"`core'"', 1, 2) == "o." {
            local om 1
            local core = substr(`"`core'"', 3, .)
        }
        local ix : list posof `"`core'"' in from
        if `ix' {
            if `om' local core : word `ix' of `omit'
            else    local core : word `ix' of `to'
        }
        else if `om' local core o.`core'
        local out `out' `eq'`core'
    }
    return local text `"`out'"'
end

program define MapMatrix
    syntax name , [from(string) to(string) omit(string)]
    local cn : colfullnames `namelist'
    local rn : rowfullnames `namelist'
    MapText `"`cn'"', from(`from') to(`to') omit(`omit')
    local cn `"`r(text)'"'
    MapText `"`rn'"', from(`from') to(`to') omit(`omit')
    local rn `"`r(text)'"'
    capture matrix colnames `namelist' = `cn'
    capture matrix rownames `namelist' = `rn'
end


* ---------------------------------------------------------------------------
* IsBase: is an expanded factor-variable term a base or empty (omitted) level?
* ---------------------------------------------------------------------------
program define IsBase, rclass
    args t
    local isb 0
    capture _ms_parse_parts `t'
    if !_rc {
        local ty `r(type)'
        if "`ty'" == "factor" {
            if r(base) == 1 | r(omit) == 1 local isb 1
        }
        else if "`ty'" == "interaction" {
            if r(omit) == 1 local isb 1
            local kn = r(k_names)
            forvalues k = 1/`kn' {
                if "`r(base`k')'" == "1" local isb 1
            }
        }
    }
    return scalar isbase = `isb'
end


* ---------------------------------------------------------------------------
* OmitName: Stata's name for a term that was dropped as collinear
* ---------------------------------------------------------------------------
program define OmitName, rclass
    args t
    if strpos("`t'", "#") | regexm("`t'", "^[0-9]+[bno]*\.") | regexm("`t'", "^c\.") {
        _ms_put_omit `t'
        return local name `"`s(ospec)'"'
    }
    else if regexm("`t'", "^([A-Za-z0-9]+)\.(.+)$") {
        * time-series operator: L.hours -> oL.hours
        return local name `"o`=regexs(1)'.`=regexs(2)'"'
    }
    else {
        return local name `"o.`t'"'
    }
end


* ---------------------------------------------------------------------------
* StripNames: column names without the omitted operator, and 0/1 flags
* ---------------------------------------------------------------------------
program define StripNames, rclass
    args m
    local cn : colnames `m'
    local nm
    local om
    foreach w of local cn {
        if substr("`w'", 1, 2) == "o." {
            local nm `nm' `=substr("`w'", 3, .)'
            local om `om' 1
        }
        else {
            local nm `nm' `w'
            local om `om' 0
        }
    }
    return local names `"`nm'"'
    return local omit  `"`om'"'
end


* ---------------------------------------------------------------------------
* Display
* ---------------------------------------------------------------------------
program define Display
    local fmt `e(dispfmt)'
    if "`fmt'" == "" local fmt "%10.4f"

    local est = upper("`e(model)'")
    if "`est'" == "" local est "IV"
    di as txt _n "`est' estimation with high-dimensional fixed effects (ivfereg)"
    di as txt "{hline 78}"
    di as txt "Number of obs" _col(28) "=" as res %14.0fc e(N)
    if e(df_a) < .     di as txt "Absorbed FE dof" _col(28) "=" as res %14.0fc e(df_a)
    if e(N_clust) < .  di as txt "Number of clusters" _col(28) "=" as res %14.0fc e(N_clust)
    if e(F) < .        di as txt "Model F statistic" _col(28) "=" as res %14.4f e(F)
    if e(chi2) < .     di as txt "Model chi2" _col(28) "=" as res %14.4f e(chi2)
    if e(r2) < .       di as txt "R-squared (within)" _col(28) "=" as res %14.4f e(r2)
    if e(r2_a) < .     di as txt "Adj R-squared (within)" _col(28) "=" as res %14.4f e(r2_a)
    if e(rmse) < .     di as txt "Root MSE" _col(28) "=" as res %14.4f e(rmse)
    di as txt "{hline 78}"

    ereturn display

    di as txt "Absorbed fixed effects: " as res `"`e(absvarlist)'"'
    if `"`e(partial)'"' != "" di as txt "Partialled out: " as res `"`e(partial)'"'
    tempname bchk
    matrix `bchk' = e(b)
    if colnumb(`bchk', "_cons") < . {
        di as txt "_cons follows reghdfe's convention (the mean of the absorbed fixed"
        di as txt "effects); with fixed effects it is not a structural parameter."
    }

    if "`e(nosummary)'" != "" exit

    tempname b V fsb fsp
    matrix `b'   = e(b)
    matrix `V'   = e(V)
    matrix `fsb' = e(fsb)
    matrix `fsp' = e(fsp)

    di as res _n "{hline 24} Results Summary {hline 37}"

    local endo `e(endovars)'
    local exex `e(exexvars)'

    di as res "==> First stage coefficients"
    local jj 0
    foreach ev of local endo {
        local ++jj
        local ii 0
        foreach zv of local exex {
            local ++ii
            local bb = `fsb'[`jj', `ii']
            local pp = `fsp'[`jj', `ii']
            if `bb' >= . continue
            Stars `pp'
            di as txt "beta for `ev' <- `zv': " _c
            di as res `fmt' `bb' as res "`r(stars)'"
        }
    }

    di as res "==> Second stage coefficients"
    foreach ev of local endo {
        local i = colnumb(`b', "`ev'")
        if `i' >= . continue
        local bb = `b'[1, `i']
        local se = sqrt(`V'[`i', `i'])
        local tt = `bb' / `se'
        if e(df_r) < . local pp = 2 * ttail(e(df_r), abs(`tt'))
        else           local pp = 2 * normal(-abs(`tt'))
        Stars `pp'
        di as txt "beta for `e(depvar)' <- `ev'_hat: " _c
        di as res `fmt' `bb' as res "`r(stars)'"
    }

    di as res "==> Weak identification"
    di as txt "Cragg-Donald Wald F statistic: " _c
    di as res `fmt' e(cdf)
    di as txt "Kleibergen-Paap rk Wald F statistic: " _c
    di as res `fmt' e(rkf)

    di as res "==> Underidentification"
    Stars `=e(rklmp)'
    di as txt "Kleibergen-Paap rk LM statistic: " _c
    di as res `fmt' e(rklm) as res "`r(stars)'"

    di as res "==> Overidentification"
    Stars `=e(hansenjp)'
    di as txt "Hansen J statistic: " _c
    di as res `fmt' e(hansenj) as res "`r(stars)'"

    if "`e(fsstored)'" != "" {
        di as txt _n "Stored estimates: " as res "`e(fsstored)' `e(ssstored)'"
    }
end


* ---------------------------------------------------------------------------
* Stars
* ---------------------------------------------------------------------------
program define Stars, rclass
    args p
    local s ""
    if `p' < 0.01      local s "***"
    else if `p' < 0.05 local s "**"
    else if `p' < 0.1  local s "*"
    return local stars "`s'"
end


* ---------------------------------------------------------------------------
* _ivfereg_select: rebuild b and V in a new column order; index 0 gives a
* zero column (base level of a factor variable or a term ivreg2 dropped)
* ---------------------------------------------------------------------------
version 15
mata:
void _ivfereg_select(string scalar bn, string scalar Vn, string scalar idxs)
{
    real rowvector ix
    real matrix    B, V, B2, V2
    real scalar    k, i, j

    ix = strtoreal(tokens(idxs))
    B  = st_matrix(bn)
    V  = st_matrix(Vn)
    k  = cols(ix)
    B2 = J(1, k, 0)
    V2 = J(k, k, 0)
    for (i = 1; i <= k; i++) {
        if (ix[i] > 0) {
            B2[i] = B[ix[i]]
            for (j = 1; j <= k; j++) {
                if (ix[j] > 0) V2[i, j] = V[ix[i], ix[j]]
            }
        }
    }
    st_matrix(bn, B2)
    st_matrix(Vn, V2)
}
end


* ---------------------------------------------------------------------------
* _ivfereg_cons: _cons and its (unscaled) sandwich without a second ivreg2 run
*   Basis [Xdm, 1]: the demeaned regressors and instruments have weighted
*   mean zero, so the bread is block diagonal and the coefficient on 1 is
*   ybar.  The scores w*e*[Xhat, 1] give the meat; c = ybar - xbar'b is then
*   a linear transform.  The scale is left to the caller's calibration
*   against the reference run; local cons_spread reports how constant it is.
* ---------------------------------------------------------------------------
mata:
void _ivfereg_cons(string scalar touse, string scalar yv, string scalar refb,
                   string scalar refV, string scalar zlist, string scalar tmpall,
                   string scalar means, string scalar wv, real scalar wty,
                   real scalar vk, string scalar clv, string scalar cls,
                   string scalar bout, string scalar Vout)
{
    string rowvector cs, nm, tv, cl
    real rowvector   keep, bv, mu, ix, sg, mx, r, all
    real matrix      Vr, X, Z, H, A, Ai, S, U, u, Vun, M, info
    string matrix    stripe
    real colvector   y, w, e, p, g
    real matrix      id
    real scalar      k, j, ybar, c, i, n

    cs   = st_matrixcolstripe(refb)[., 2]'
    keep = (substr(cs, 1, 2) :!= "o.")
    ix   = select(1..cols(cs), keep)
    nm   = cs[ix]
    k    = cols(nm)
    bv   = st_matrix(refb)[ix]
    Vr   = st_matrix(refV)[ix, ix]

    tv  = tokens(tmpall)
    all = 1..cols(tv)
    mu  = strtoreal(tokens(means))
    mx  = J(1, k, 0)
    for (j = 1; j <= k; j++) mx[j] = mu[select(all, tv :== nm[j])]
    ybar = mu[select(all, tv :== yv)]

    y = st_data(., yv, touse)
    X = st_data(., nm, touse)
    Z = st_data(., tokens(zlist), touse)
    if (wv == "") w = J(rows(y), 1, 1)
    else          w = st_data(., wv, touse)

    e = y - X * bv'
    H = (Z * (invsym(cross(Z, w, Z)) * cross(Z, w, X)), J(rows(y), 1, 1))
    Z = .
    X = .
    A  = cross(H, w, H)
    Ai = invsym(A)

    if (vk == 0) {
        // ivreg2's sigma^2 = e'We/N, N = sum of fweights or the observations
        if (wty == 2) S = A * (cross(e, w, e) / sum(w))
        else          S = A * (cross(e, w, e) / rows(y))
    }
    else if (vk == 1) {
        if (wty == 2) S = cross(H, w :* e:^2, H)
        else          S = cross(H, (w :* e):^2, H)
    }
    else {
        u  = H :* (w :* e)
        cl = tokens(clv)
        S  = J(k + 1, k + 1, 0)
        for (i = 1; i <= cols(cl); i++) {
            id   = st_data(., cl[i], touse)
            p    = order(id, 1)
            info = panelsetup(id[p], 1)
            U    = panelsum(u[p, .], info)
            S    = S + cross(U, U)
        }
        if (cols(cl) == 2) {
            // intersection of the two clusterings, subtracted (Cameron,
            // Gelbach and Miller), from a joint sort
            id   = st_data(., cl, touse)
            p    = order(id, (1, 2))
            id   = id[p, .]
            n    = rows(id)
            g    = runningsum(1 \ ((id[2..n, 1] :!= id[1..n-1, 1]) :| (id[2..n, 2] :!= id[1..n-1, 2])))
            info = panelsetup(g, 1)
            U    = panelsum(u[p, .], info)
            S    = S - cross(U, U)
        }
    }
    Vun = Ai * S * Ai

    r = diagonal(Vr)' :/ diagonal(Vun[1..k, 1..k])'
    r = select(r, (r :> 0) :& (r :< .))
    if (cols(r) == 0) {
        st_local("cons_spread", ".")
        return
    }
    st_local("cons_spread", strofreal((max(r) - min(r)) / ((max(r) + min(r)) / 2), "%21.0g"))

    M = I(k + 1)
    M[k + 1, 1..k] = -mx
    c = ybar - mx * bv'
    st_matrix(bout, (bv, c))
    st_matrix(Vout, M * Vun * M')
    stripe = (J(k + 1, 1, ""), (nm, "_cons")')
    st_matrixcolstripe(bout, stripe)
    st_matrixcolstripe(Vout, stripe)
    st_matrixrowstripe(Vout, stripe)
}
end
