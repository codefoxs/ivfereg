{smcl}
{* *! version 0.2.1 30Nov2026}{...}
{vieweralsosee "fereg" "help fereg"}{...}
{vieweralsosee "ivreg2" "help ivreg2"}{...}
{vieweralsosee "ivreghdfe" "help ivreghdfe"}{...}
{vieweralsosee "ivreghdfe2" "help ivreghdfe2"}{...}
{title:Title}

{p2colset 5 18 20 2}{...}
{p2col :{hi:ivfereg} {hline 2}}IV regression with high-dimensional fixed effects absorbed by {help fereg}, ivreg2 diagnostics, a reported constant, and both stages saved{p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 16 2}
{cmd:ivfereg} {depvar} [{it:exogvars}] {cmd:(}{it:endog} {cmd:=} {it:instruments}{cmd:)}
[{it:exogvars}] {ifin} {weight} {cmd:,} {opt absorb(absvars)} [{it:options}]

{pstd}
{it:weight} may be {opt aweight}, {opt fweight} or {opt pweight}. Factor
variables and time-series operators are allowed in every variable list except
{depvar} (see {help fvvarlist} and {help tsvarlist}).

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{syntab :Model}
{synopt :{opt absorb(absvars)}}required; fixed effects, in {help fereg} syntax{p_end}
{synopt :{opt nocons:tant}}do not report {cmd:_cons} (output then equals {help ivreghdfe}){p_end}
{synopt :{opt partial(varlist)}}partial these exogenous regressors out (FWL), as in {help ivreghdfe}; they must appear among {it:exogvars}{p_end}
{synopt :{opt liml}, {opt gmm2s}, {opt cue}, ...}any {help ivreg2} estimator option{p_end}

{syntab :SE}
{synopt :{opt r:obust}, {opt cl:uster(varlist)}}or {opt vce(robust)}, {opt vce(cluster varlist)}; multi-way clustering allowed{p_end}
{synopt :{opt bw()}, {opt kernel()}}HAC, passed to {help ivreg2}{p_end}

{syntab :Absorption (passed to fereg)}
{synopt :{opt tol:erance(#)}}default {cmd:1e-10}{p_end}
{synopt :{opt iter:ate()}, {opt sol:ver()}, {opt prec:onditioner()}, {opt thr:eads()}, {opt dof()}}fereg options{p_end}
{synopt :{opt keepsin:gletons}}keep singleton groups{p_end}

{syntab :Reporting}
{synopt :{opt first}}display the first-stage {help fereg} tables{p_end}
{synopt :{opt sto:re(name)}}store {it:name}{cmd:_second} and {it:name}{cmd:_first} ({it:name}{cmd:_first1}, ... with several endogenous regressors){p_end}
{synopt :{opt res:iduals(newvar)}}save the second-stage residuals{p_end}
{synopt :{opt f:ormat(%fmt)}}format of the summary block; default {cmd:%10.4f}{p_end}
{synopt :{opt nosum:mary}}suppress the summary block{p_end}
{synopt :{opt timeit}}report the time spent absorbing and estimating{p_end}
{synoptline}


{title:Description}

{pstd}
{cmd:ivfereg} produces the same slopes, standard errors and diagnostic
statistics as {help ivreghdfe}, plus the constant term of {help ivreghdfe2},
but removes the fixed effects with {help fereg}'s solver instead of reghdfe's.

{pstd}
Steps: (1) each variable is residualised on the fixed effects with
{cmd:fereg ..., residuals()}. The first call fixes the sample after singleton
removal and the absorbed degrees of freedom, including fixed effects nested in
the clusters. (2) {help ivreg2} is run on the demeaned data with
{cmd:noconstant small sdofminus(}{it:df_a}{cmd:)}, which is what
{help ivreghdfe} does internally; slopes, VCE and all diagnostics come from
this run. (3) Unless {opt noconstant} is given, {cmd:_cons} is computed. For
2SLS/IV with an unadjusted, robust or one- or two-way clustered VCE, its
sandwich is computed directly in Mata from the reference residuals
({cmd:e(consmethod)} = {cmd:direct}). Otherwise (LIML, GMM, kernel/HAC VCE,
three or more cluster variables) the sample means are added back and
{help ivreg2} is run again with a constant ({cmd:augmented}, the method of
{help ivreghdfe2}). Either way the slopes must be reproduced, and the ratio of
the variances to the reference ones gives the small-sample factor applied to
the {cmd:_cons} row. (4) The first stage is estimated with {help fereg}.

{pstd}
{cmd:_cons} follows reghdfe's convention (ybar - xbar'b) and is not a
structural parameter.


{title:Limitations}

{pstd}
With efficient GMM ({opt gmm2s}, {opt cue}) and a fixed effect nested in the
cluster variable, the constant is not identified; {cmd:ivfereg} then reports
the results without {cmd:_cons} (identical to {help ivreghdfe}), where
{help ivreghdfe2} stops with error 506. With {opt bw()}/{opt kernel()} the
stored first stage uses {cmd:vce(robust)}.

{pstd}
Factor variables: base levels come back as zero columns (e.g. {cmd:1b.race},
{cmd:1b.ind_code#co.tenure}); levels that are collinear with the fixed effects,
such as a time-invariant category under {cmd:absorb(id)}, are reported as omitted
(e.g. {cmd:2o.race}). {help ivreghdfe2} rejects factor variables.

{pstd}
{opt partial()}: the partialled regressors are not reported, {cmd:_cons} is
partialled out with them and is not reported either, and the identification
statistics, {cmd:df_m}, {cmd:partial_ct} and {cmd:partialcons} equal those of
{help ivreghdfe}. The first stage still contains them. {help ivreghdfe2} rejects
{opt partial()}.

{pstd}
Most of the run time is spent in {help ivreg2},
so on large data {cmd:ivfereg} is several times faster than
{help ivreghdfe2} but only about as fast as {help ivreghdfe}.


{title:Examples}

{phang2}{cmd:. webuse nlswork, clear}{p_end}
{phang2}{cmd:. ivfereg ln_wage age tenure (ttl_exp = hours union), absorb(idcode year) cluster(idcode) store(m)}{p_end}
{phang2}{cmd:. esttab m_first m_second}{p_end}


{phang2}{cmd:. ivfereg ln_wage age i.msp c.age#c.age (ttl_exp = hours union), absorb(idcode year) cluster(idcode)}{p_end}
{phang2}{cmd:. ivfereg ln_wage age tenure south (ttl_exp = hours union), absorb(idcode year) cluster(idcode) partial(tenure south)}{p_end}


{title:Stored results}

{pstd}
All {help ivreg2} results of the reference run (with {cmd:partial_ct},
{cmd:partialcons} and {cmd:df_m} booked as {help ivreghdfe} books them), plus:

{synoptset 22 tabbed}{...}
{synopt :{cmd:e(df_a)}, {cmd:e(N_hdfe)}, ...}absorbed-FE metadata from {help fereg}{p_end}
{synopt :{cmd:e(rklm)}, {cmd:e(rklmp)}}Kleibergen-Paap LM statistic and p-value{p_end}
{synopt :{cmd:e(hansenj)}, {cmd:e(hansenjp)}}Hansen J and p-value{p_end}
{synopt :{cmd:e(smallfac)}}factor applied to the {cmd:_cons} row{p_end}
{synopt :{cmd:e(chk_b)}, {cmd:e(chk_v)}}internal verification of the {cmd:_cons} computation{p_end}
{synopt :{cmd:e(df_r_ref)}}residual df of the reference run{p_end}
{synopt :{cmd:e(consmethod)}}{cmd:direct} ({cmd:_cons} computed in Mata) or {cmd:augmented} (second {help ivreg2} run with the means added back){p_end}
{synopt :{cmd:e(fsb)}, {cmd:e(fsp)}}first-stage coefficients and p-values of the excluded instruments{p_end}
{synopt :{cmd:e(time_absorb)}, {cmd:e(time_iv)}}timing in seconds{p_end}
