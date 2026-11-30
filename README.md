# ivfereg

English | [简体中文](README_zh.md) | [Project page](https://codefoxs.github.io/ivfereg/)

IV regression (2SLS / LIML / GMM2S) with high-dimensional fixed effects for Stata.
Fixed effects are absorbed by [`fereg`](https://github.com/johannes-schmieder/fereg)'s
native solver; the slopes, standard errors and every diagnostic statistic come from
`ivreg2` and are identical to `ivreghdfe`. Like
[`ivreghdfe2`](https://github.com/codefoxs/ivreghdfe2), it also reports a constant
term and saves both stages as estimation results.

> Prototype, version 0.2.1 (0.2.0 added factor variables and `partial()`; 0.2.1 computes `_cons` directly).

## Install

```stata
* dependencies
net install fereg, from("https://raw.githubusercontent.com/johannes-schmieder/fereg/v0.6.8/") replace
ssc install ivreg2, replace
ssc install ranktest, replace

* ivfereg
cap ado uninstall ivfereg
net install ivfereg, from("https://raw.githubusercontent.com/codefoxs/ivfereg/main/") replace
```

Restart Stata after installing or updating `fereg`, so the new native plugin is loaded.

## Usage

```stata
webuse nlswork, clear
ivfereg ln_wage age tenure (ttl_exp = hours union), absorb(idcode year) ///
    cluster(idcode) store(m)
esttab m_first m_second
```

Options: `absorb()` (required), `cluster()` / `robust` / `vce()`, `small`, `liml`,
`gmm2s`, `bw()` / `kernel()`, weights `aw fw pw`, `noconstant`, `first`,
`store(name)`, `format()`, `nosummary`, `residuals(newvar)`, `keepsingletons`,
and the `fereg` solver options `tolerance()`, `iterate()`, `solver()`,
`preconditioner()`, `threads()`, `dof()`. See `help ivfereg`.

## How it compares

| | ivreg2 | ivreghdfe | ivreghdfe2 | **ivfereg** |
|---|---|---|---|---|
| Fixed effects | dummies or `partial()` | reghdfe (Mata) | reghdfe (Mata) | **fereg (Rust plugin)** |
| Full ivreg2 diagnostics (KP, CD, Hansen J, ...) | ✓ | ✓ | ✓ | ✓ (identical to ivreghdfe) |
| Constant term with absorbed FE | – | ✗ | ✓ | ✓ |
| First stage saved as estimates | ✗ | ✗ | ✓ | ✓ |
| Summary block (first stage, weak IV, J) | ✗ | ✗ | ✓ | ✓ |
| Singletons dropped, nested-FE dof | – | ✓ | ✓ | ✓ (fereg, same counts) |
| `gmm2s` with FE nested in cluster | – | ✓ (no `_cons`) | ✗ r(506) | ✓ (no `_cons`, as ivreghdfe) |
| Factor variables (`i.`, `c.#c.`, `ib3.`) | ✓ | ✓ | ✗ | ✓ |
| `partial()` | ✓ | ✓ | ✗ | ✓ (same results as ivreghdfe) |

### Speed

Simulated data, `cluster(firm)`, `tolerance(1e-10)`, seconds on one Windows machine,
fereg 0.6.8 with 14 threads:

| Data | ivreg2 (dummies) | ivreghdfe | ivreghdfe2 | ivfereg |
|---|---:|---:|---:|---:|
| 50k obs, 500 firms, `absorb(firm year)` | 14.80 | 0.32 | 1.18 | 0.42 |
| 1M obs, 50k firms, `absorb(firm year)` | – | 5.29 | 20.09 | 6.27 |
| 3M obs, 200k firms, `absorb(firm year ind#year)` | – | 23.39 | 108.97 | **23.04** |
| 5M obs, worker–firm panel, `absorb(worker firm year)` | – | 72.09 | 290.90 | **24.70** |

Best of two runs (ivreghdfe2 one run; the ivreg2 column is from an earlier run).
The first three designs assign firms at random, so the fixed effects are easy to
absorb (reghdfe converges in 5 iterations at 1M obs). The last one is a hard case:
500k workers observed for 10 years who move to a random one of 50k firms with
probability 0.1 a year, so workers and firms are weakly connected and reghdfe needs
38 iterations. All four commands give the same coefficient and standard error.
Timings on this machine vary by 10–20% between runs.

`ivfereg` is 3–12× faster than `ivreghdfe2`, while giving the same extra output
(`_cons`, saved first stages). Against `ivreghdfe` it depends on how hard the fixed
effects are to absorb. When they are easy, the two are on a par: absorbing takes
6.1 s of the 23.0 s at 3M obs, and the rest is spent inside `ivreg2` computing the VCE
and the diagnostics, which `ivreghdfe` has to do as well. When they are hard, fereg's
Rust solver pays off: on the worker–firm panel absorbing takes 6.7 s of 24.7 s, and
`ivfereg` is 2.9× faster than `ivreghdfe` (72.1 s). Since 0.2.1 the constant no longer needs a second `ivreg2` run, which
saves about 1 s at 1M obs (A/B in one session: 7.4–7.7 s → 6.3–6.8 s).

## How it works

1. Each variable is residualised on the fixed effects with
   `fereg v, absorb() residuals()`. The first call carries the weights and the
   cluster variables, so it fixes the sample after singleton removal and counts the
   absorbed degrees of freedom (including fixed effects nested in clusters) the way
   reghdfe does.
2. `ivreg2 ..., noconstant small sdofminus(df_a)` on the demeaned data — exactly what
   `ivreghdfe` runs internally. Slopes, VCE and all diagnostics come from this run.
3. `_cons` = ȳ − x̄′b. For 2SLS / IV with an unadjusted, robust or one- or two-way
   clustered VCE, its sandwich is computed directly in Mata from the reference
   residuals (`e(consmethod)` = `direct`). Otherwise (LIML, GMM, kernel/HAC VCE,
   three or more cluster variables) the sample means are added back and `ivreg2`
   is run once more with a constant (`augmented`, the method of `ivreghdfe2`). Either
   way the command checks that the slopes are unchanged and that the variance ratio
   against the reference run is a single scalar, then uses it to scale the `_cons`
   row.
4. Each first stage is estimated with `fereg` and can be stored.

## Validation

`tests/test_ivfereg.do` (webuse nlswork) compares `ivfereg` with `ivreghdfe2` /
`ivreghdfe` on five VCE types (unadjusted, robust, one-way and two-way cluster),
aw/pw/fw weights, LIML, GMM2S, two endogenous regressors, `noconstant`,
time-series operators, three sets of fixed effects, residuals and the first stage,
plus factor variables (interactions, base levels, factor instruments and endogenous
interactions, FE-collinear levels) and `partial()` under cluster, robust, GMM2S,
LIML and aweights, against `ivreghdfe`. All 85 checks of `e(b)`, `e(V)` and every scalar pass with relative differences
below 1e-8 (the 50 checks of version 0.1.0 under both fereg 0.5.0 and 0.6.8;
the full suite under 0.6.8).

## Notes

- Open `fereg` issues were checked against this command. Almost all concern PPML
  separation (`feppml`), which `ivfereg` does not use. The OLS cluster-variable case
  bug described in fereg issue #29 does not reproduce in 0.5.0 or 0.6.8
  (`cluster(IDcode)` and a lowercase twin variable both give the right cluster
  count).
- With `bw()` / `kernel()` the stored first stage uses `vce(robust)`; `fereg` has no
  HAC option. The second stage is unaffected.
- Another package, [leoliu0/fereg](https://github.com/leoliu0/fereg), also installs
  a command named `fereg`. `ivfereg` requires johannes-schmieder/fereg.
- Factor-variable levels collinear with the fixed effects (e.g. `i.race` with
  `absorb(idcode)`) are reported as omitted (`2o.race`). `ivreghdfe` keeps such
  columns with near-zero variation, which can leave it with huge condition numbers
  and a missing Hansen J.
- With `partial()`, `_cons` is partialled out and not reported, as in `ivreghdfe`.
- `_cons` follows reghdfe's convention (the mean of the absorbed fixed effects); it
  is not a structural parameter.

## License

MIT
