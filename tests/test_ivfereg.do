*! test_ivfereg.do -- numerical equivalence tests: ivfereg vs ivreghdfe2 / ivreghdfe
*  Run with:  do tests/test_ivfereg.do

clear all
set more off
set linesize 160
capture log close _all
log using "D:/Code/Github/ivfereg/tests/test_results.log", replace text
adopath ++ "D:/Code/Github/ivfereg"
discard
which ivfereg

global NFAIL 0
global NPASS 0

* mchk <label> <ref> <new> [tol]: every column of the reference, full matrix
capture program drop mchk
program define mchk
    args label m1 m2 tol
    if "`tol'" == "" local tol 1e-7
    local rn : rownames `m1'
    local cn : colnames `m1'
    local bad 0
    local worst 0
    local r 0
    foreach rv of local rn {
        local ++r
        local i2 = rownumb(`m2', "`rv'")
        if rowsof(`m1') == 1 local i2 1
        foreach cv of local cn {
            local c1 = colnumb(`m1', "`cv'")
            local c2 = colnumb(`m2', "`cv'")
            if `c2' >= . | `i2' >= . {
                di as err "    absent from new matrix: `rv' / `cv'"
                local bad 1
                continue
            }
            local a = `m1'[`r', `c1']
            local b = `m2'[`i2', `c2']
            if missing(`a') & missing(`b') continue
            local d = abs(`a' - `b') / max(1, abs(`a'))
            if `d' > `worst' local worst = `d'
            if `d' > `tol' local bad 1
        }
    }
    if `bad' {
        di as err "FAIL  `label'  worst rel diff " %8.2e `worst'
        global NFAIL = $NFAIL + 1
    }
    else {
        di as txt "pass  `label'  worst rel diff " %8.2e `worst'
        global NPASS = $NPASS + 1
    }
end

* echk <label> <tol>: compares stored scalars of estimates REF vs NEW
capture program drop echk
program define echk
    args label tol
    if "`tol'" == "" local tol 1e-7
    qui estimates restore REF
    local sl : e(scalars)
    foreach s of local sl {
        local R_`s' = e(`s')
    }
    qui estimates restore NEW
    local bad
    local worst 0
    local skip partial_ct partialcons
    foreach s of local sl {
        if `: list s in skip' continue
        local a = `R_`s''
        local b = e(`s')
        if missing(`a') & missing(`b') continue
        local d = abs(`a' - `b') / max(1, abs(`a'))
        if `d' > `worst' local worst = `d'
        if `d' > `tol' | missing(`d') local bad `bad' `s'(`a' vs `b')
    }
    if "`bad'" != "" {
        di as err "FAIL  `label' scalars: `bad'"
        global NFAIL = $NFAIL + 1
    }
    else {
        di as txt "pass  `label' scalars  worst rel diff " %8.2e `worst'
        global NPASS = $NPASS + 1
    }
end

capture program drop cmpspec
program define cmpspec
    args label ref new
    qui `ref'
    tempname b1 V1
    matrix `b1' = e(b)
    matrix `V1' = e(V)
    qui estimates store REF
    qui `new'
    tempname b2 V2
    matrix `b2' = e(b)
    matrix `V2' = e(V)
    qui estimates store NEW
    mchk `label'_b `b1' `b2'
    mchk `label'_V `V1' `V2'
    echk `label'
end

webuse nlswork, clear
qui keep if !missing(ln_wage, ttl_exp, age, tenure, not_smsa, south, ///
                     hours, union, idcode, year, race, ind_code, msp, nev_mar, wks_work)
qui gen double w = 1 + mod(idcode, 5)
xtset idcode year

local M  ln_wage age tenure not_smsa south (ttl_exp = hours union)
local O  absorb(idcode year) tolerance(1e-10) nosummary

* ---- TEST 1: vce variants, ivfereg vs ivreghdfe2 (b and V include _cons)
local i 0
foreach o in "" "robust" "cluster(idcode)" "cluster(ind_code)" "cluster(idcode year)" {
    local ++i
    cmpspec v`i' "ivreghdfe2 `M', `O' `o'" "ivfereg `M', `O' `o'"
}

* ---- TEST 2: weights
cmpspec aw "ivreghdfe2 `M' [aw=w], `O' cluster(idcode)" "ivfereg `M' [aw=w], `O' cluster(idcode)"
cmpspec pw "ivreghdfe2 `M' [pw=w], `O' cluster(idcode)" "ivfereg `M' [pw=w], `O' cluster(idcode)"
cmpspec fw "ivreghdfe2 `M' [fw=w], `O' robust" "ivfereg `M' [fw=w], `O' robust"

* ---- TEST 3: estimators, multiple endogenous, noconstant, ts operators
cmpspec liml "ivreghdfe2 `M', `O' cluster(idcode) liml" "ivfereg `M', `O' cluster(idcode) liml"
cmpspec gmm  "ivreghdfe2 `M', `O' cluster(ind_code) gmm2s" "ivfereg `M', `O' cluster(ind_code) gmm2s"
cmpspec gmmr "ivreghdfe2 `M', `O' robust gmm2s" "ivfereg `M', `O' robust gmm2s"
* nested FE in cluster: ivreghdfe2 stops; ivfereg falls back to ivreghdfe's no-constant output
cmpspec gmmn "ivreghdfe `M', absorb(idcode year) tolerance(1e-10) cluster(idcode) gmm2s" "ivfereg `M', `O' cluster(idcode) gmm2s"
local M2 ln_wage age not_smsa (ttl_exp tenure = hours union wks_work south)
cmpspec endo2 "ivreghdfe2 `M2', `O' cluster(idcode)" "ivfereg `M2', `O' cluster(idcode)"
cmpspec nocons "ivreghdfe `M', absorb(idcode year) tolerance(1e-10) cluster(idcode)" "ivfereg `M', `O' cluster(idcode) noconstant"
cmpspec ts "ivreghdfe2 ln_wage L.tenure age (ttl_exp = L.hours union), `O' cluster(idcode)" "ivfereg ln_wage L.tenure age (ttl_exp = L.hours union), `O' cluster(idcode)"
cmpspec fe3 "ivreghdfe2 `M', absorb(idcode year ind_code) tolerance(1e-10) nosummary cluster(idcode)" "ivfereg `M', absorb(idcode year ind_code) tolerance(1e-10) nosummary cluster(idcode)"

* ---- TEST 4: residuals and stored first stage
qui ivreghdfe `M', absorb(idcode year) tolerance(1e-10) cluster(idcode) resid(r1)
qui ivfereg `M', `O' cluster(idcode) residuals(r2) store(m)
qui gen double dr = abs(r1 - r2)
qui summarize dr
if r(max) < 1e-7 {
    di as txt "pass  residuals max diff " %8.2e r(max)
    global NPASS = $NPASS + 1
}
else {
    di as err "FAIL  residuals max diff " %8.2e r(max)
    global NFAIL = $NFAIL + 1
}
qui reghdfe ttl_exp hours union age tenure not_smsa south, absorb(idcode year) cluster(idcode) tol(1e-10)
tempname fb1 fb2
matrix `fb1' = e(b)
qui estimates restore m_first
matrix `fb2' = e(b)
mchk first_b `fb1' `fb2' 1e-6

* ---- TEST 5: factor variables (ivreghdfe2 rejects them; reference is ivreghdfe)
local R absorb(idcode year) tolerance(1e-10)
cmpspec fv1 "ivreghdfe ln_wage age tenure i.msp c.age#c.age i.ind_code#c.tenure (ttl_exp = hours union), `R' cluster(idcode)" ///
            "ivfereg ln_wage age tenure i.msp c.age#c.age i.ind_code#c.tenure (ttl_exp = hours union), `O' cluster(idcode)"
* race is time-invariant, hence absorbed by idcode: its levels must come back omitted
qui ivfereg ln_wage age i.race (ttl_exp = hours union), `O' cluster(idcode)
tempname rb
matrix `rb' = e(b)
if colnumb(`rb', "1b.race") < . & colnumb(`rb', "2o.race") < . & `rb'[1, colnumb(`rb', "2o.race")] == 0 & _se[ttl_exp] < . {
    di as txt "pass  fv_absorbed  race levels omitted"
    global NPASS = $NPASS + 1
}
else {
    di as err "FAIL  fv_absorbed  names: `: colnames `rb''"
    global NFAIL = $NFAIL + 1
}
cmpspec fv2 "ivreghdfe ln_wage age i.ind_code (ttl_exp = hours union), `R' robust" ///
            "ivfereg ln_wage age i.ind_code (ttl_exp = hours union), `O' robust"
cmpspec fv3 "ivreghdfe ln_wage age tenure (ttl_exp = i.msp hours union), `R' cluster(idcode)" ///
            "ivfereg ln_wage age tenure (ttl_exp = i.msp hours union), `O' cluster(idcode)"
cmpspec fvts "ivreghdfe ln_wage c.age#c.tenure ib3.ind_code (ttl_exp = L.hours union), `R' cluster(idcode)" ///
             "ivfereg ln_wage c.age#c.tenure ib3.ind_code (ttl_exp = L.hours union), `O' cluster(idcode)"
cmpspec fvendo "ivreghdfe ln_wage age (ttl_exp c.tenure#c.tenure = hours union wks_work south), `R' cluster(idcode)" ///
               "ivfereg ln_wage age (ttl_exp c.tenure#c.tenure = hours union wks_work south), `O' cluster(idcode)"
* _cons with factor variables equals _cons with hand-made dummies, which is
* checked against ivreghdfe2 in TEST 1
qui tab ind_code, gen(ind_)
qui ivfereg ln_wage age ind_2-ind_12 (ttl_exp = hours union), `O' cluster(idcode)
local c1 = _b[_cons]
local s1 = _se[_cons]
qui ivfereg ln_wage age i.ind_code (ttl_exp = hours union), `O' cluster(idcode)
local d = max(abs(_b[_cons] - `c1') / max(1, abs(`c1')), abs(_se[_cons] - `s1') / max(1, abs(`s1')))
if `d' < 1e-7 {
    di as txt "pass  fv_cons  rel diff " %8.2e `d'
    global NPASS = $NPASS + 1
}
else {
    di as err "FAIL  fv_cons  rel diff " %8.2e `d'
    global NFAIL = $NFAIL + 1
}

* ---- TEST 6: partial()
cmpspec p1 "ivreghdfe `M', `R' cluster(idcode) partial(tenure south)" "ivfereg `M', `O' cluster(idcode) partial(tenure south)"
cmpspec p2 "ivreghdfe `M', `R' robust partial(not_smsa)" "ivfereg `M', `O' robust partial(not_smsa)"
cmpspec p3 "ivreghdfe `M', `R' cluster(ind_code) gmm2s partial(tenure)" "ivfereg `M', `O' cluster(ind_code) gmm2s partial(tenure)"
cmpspec p4 "ivreghdfe `M', `R' cluster(idcode) liml partial(tenure south)" "ivfereg `M', `O' cluster(idcode) liml partial(tenure south)"
cmpspec p5 "ivreghdfe `M' [aw=w], `R' cluster(idcode) partial(south)" "ivfereg `M' [aw=w], `O' cluster(idcode) partial(south)"
cmpspec pfv "ivreghdfe ln_wage age i.ind_code (ttl_exp = hours union), `R' cluster(idcode) partial(i.ind_code)" ///
            "ivfereg ln_wage age i.ind_code (ttl_exp = hours union), `O' cluster(idcode) partial(i.ind_code)"

di as res _n "PASS = $NPASS   FAIL = $NFAIL"
log close
