*! Version 0.1.0 30Nov2026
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
    if `"`partial'"' != "" {
        di as err "option partial() is not supported by ivfereg"
        di as err "  put the variables to be partialled out in absorb() or the exogenous list"
        exit 198
    }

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

    * factor variables are not supported: every column is demeaned one at a
    * time, and an expanded factor list would have to be tracked level by level
    foreach v in `depvar' `endo' `exex' `inexog' {
        local lv = lower("`v'")
        if strpos("`v'", "#")                       ///
        |  regexm("`lv'", "^i[bn0-9()/., ]*\.")     ///
        |  regexm("`lv'", "^[0-9]+[bno]*\.")        ///
        |  regexm("`lv'", "^c\.") {
            di as err "ivfereg does not support factor variables ({bf:`v'})"
            di as err "  put categorical variables in absorb() instead"
            exit 198
        }
    }

    * resolve time-series operators into plain variables (1:1, order preserved)
    foreach grp in depvar endo exex inexog {
        local orig `"``grp''"'
        if `"`orig'"' == "" continue
        tsrevar `orig'
        local `grp'_r `r(varlist)'
    }

    marksample touse
    markout `touse' `depvar_r' `endo_r' `exex_r' `inexog_r'
    if `"`cluster'"' != "" markout `touse' `cluster', strok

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
    foreach grp in depvar endo inexog exex {
        local dm_`grp'
        local nv : word count ``grp'_r'
        forvalues t = 1/`nv' {
            local v  : word `t' of ``grp'_r'
            local vn : word `t' of ``grp''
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
            }
            local means `means' `mv'
            local dm_`grp' `dm_`grp'' `d`ii''
            local tmpall  `tmpall'  `d`ii''
            local dispall `dispall' `vn'
        }
    }
    timer off 91

    * ivreghdfe uses the absorbed dof as the small-sample adjustment, and 1 when
    * every fixed effect is nested inside the clusters
    local sdm = `F_df_a'
    if `sdm' == 0 local sdm 1

    timer clear 92
    timer on 92

    * ----------------------------------------------------- reference IV run
    * ivreg2 on the within-transformed data, with the constant suppressed and
    * the small-sample correction applied, is exactly what ivreghdfe does
    * internally after its own partialling out.
    qui ivreg2 `dm_depvar' `dm_inexog' (`dm_endo' = `dm_exex') if `esample' `wt', ///
        noconstant small sdofminus(`sdm') `ivopts' nooutput

    if `"`residuals'"' != "" {
        qui predict double `residuals' if `esample', residuals
        label variable `residuals' "ivfereg residuals"
    }

    tempname bref Vref
    matrix `bref' = e(b)
    matrix `Vref' = e(V)
    MapMatrix `bref', from(`tmpall') to(`dispall')
    MapMatrix `Vref', from(`tmpall') to(`dispall')

    local ref_df_r = e(df_r)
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
        MapText `"`val'"', from(`tmpall') to(`dispall')
        local M_`m' `"`r(text)'"'
    }
    foreach x of local exlist {
        tempname X_`x'
        matrix `X_`x'' = e(`x')
        MapMatrix `X_`x'', from(`tmpall') to(`dispall')
    }

    * ivreghdfe books the absorbed dof as partialled-out regressors; ivreg2 run
    * through sdofminus() counts them in df_m instead
    capture scalar `S_df_m' = `S_df_m' - `sdm'
    capture scalar `S_partial_ct' = `sdm'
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
    local qui1 = cond("`first'" == "", "qui", "")
    local nendo : word count `endo'
    local nexex : word count `exex'

    tempname fsb fsp fb fV
    matrix `fsb' = J(`nendo', `nexex', .)
    matrix `fsp' = J(`nendo', `nexex', .)

    local fsstored
    forvalues j = 1/`nendo' {
        local ev : word `j' of `endo'
        if "`first'" != "" {
            di as txt _n "{hline 78}"
            di as res "First stage: `ev'"
            di as txt "{hline 78}"
        }
        `qui1' fereg `ev' `exex' `inexog' if `esample' `wt', absorb(`absorb') `fevce' `feopts'

        matrix `fb' = e(b)
        matrix `fV' = e(V)
        forvalues i = 1/`nexex' {
            local zn : word `i' of `exex'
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
            local fsname = cond(`nendo' == 1, "`store'_first", "`store'_first`j'")
            capture estimates drop `fsname'
            estimates store `fsname'
            local fsstored `fsstored' `fsname'
        }
    }
    * cosmetic only -- names carrying time-series operators can be rejected here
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
    if "`noconstant'" == "" {
        * Add the sample means back to the within-transformed variables so that
        * the intercept is identified again.  This is reghdfe's "regression
        * through the means" convention; by FWL it leaves slopes and residuals
        * untouched.
        local k0 : word count `tmpall'
        forvalues t = 1/`k0' {
            local dv : word `t' of `tmpall'
            local mv : word `t' of `means'
            qui replace `dv' = `dv' + `mv' if `esample'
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
            di as txt "note: the constant cannot be identified with this estimator and vce;"
            di as txt "      results are reported without _cons (as ivreghdfe does)"
        }
    }

    if "`noconstant'" != "" | `consfail' {
        matrix `b' = `bref'
        matrix `V' = `Vref'
    }
    else {
        matrix `b' = e(b)
        matrix `V' = e(V)

        * map the temporary variables back onto the names the user typed
        local cn : colnames `b'
        local newnames
        local refidx
        foreach nm of local cn {
            if "`nm'" == "_cons" {
                local newnames `newnames' _cons
                local refidx `refidx' 0
            }
            else {
                local ix : list posof "`nm'" in tmpall
                if `ix' == 0 {
                    di as err "internal error: cannot map coefficient `nm' back to a variable"
                    exit 498
                }
                local dn : word `ix' of `dispall'
                local jx = colnumb(`bref', "`dn'")
                if `jx' >= . {
                    di as err "internal error: `dn' is absent from the reference estimates"
                    exit 498
                }
                local newnames `newnames' `dn'
                local refidx `refidx' `jx'
            }
        }
        matrix colnames `b' = `newnames'
        matrix colnames `V' = `newnames'
        matrix rownames `V' = `newnames'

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
            local nm : word `i' of `newnames'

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
* MapText / MapMatrix: rename the internal tempvars back to the user's names
* ---------------------------------------------------------------------------
program define MapText, rclass
    syntax anything(everything) , [from(string) to(string)]
    local text `anything'
    local n : word count `from'
    forvalues i = 1/`n' {
        local f : word `i' of `from'
        local t : word `i' of `to'
        local text : subinstr local text "`f'" "`t'", all
    }
    return local text `"`text'"'
end

program define MapMatrix
    syntax name , [from(string) to(string)]
    local cn : colfullnames `namelist'
    local rn : rowfullnames `namelist'
    MapText `"`cn'"', from(`from') to(`to')
    local cn `"`r(text)'"'
    MapText `"`rn'"', from(`from') to(`to')
    local rn `"`r(text)'"'
    capture matrix colnames `namelist' = `cn'
    capture matrix rownames `namelist' = `rn'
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
    di as txt "_cons follows reghdfe's convention (the mean of the absorbed fixed"
    di as txt "effects); with fixed effects it is not a structural parameter."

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
