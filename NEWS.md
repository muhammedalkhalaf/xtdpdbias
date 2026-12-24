# xtdpdbias 1.0.1

* `xtlsdvc()`: a warning reports units with gaps in the time variable and rows with missing values. The affected rows were already left out, without a message; the estimates do not change.
* `xtlsdvc()`: `seed` no longer changes the state of the random number generator of the session.

# xtdpdbias 1.0.0

* First release.
* `xtlsdvc()`: bias-corrected LSDV estimator (Kiviet 1995; Bun and Kiviet
  2003; Bruno 2005) with Anderson-Hsiao, Arellano-Bond, Blundell-Bond or
  user-supplied initial values and parametric bootstrap standard errors.
* `xtdpdbc()`: bias-corrected method of moments estimator (Breitung,
  Kripfganz and Hayakawa 2022) with fixed, random or hybrid effects,
  higher-order lags, time effects and conventional, robust or unadjusted
  standard errors, optionally robust to cross-sectional dependence.
* `xtdpdqml()`: quasi-maximum likelihood estimators of Hsiao, Pesaran and
  Tahmiscioglu (2002) and Bhargava and Sargan (1983) for unbalanced panels,
  with stationarity restrictions in both models and projections of the
  initial observations on first differences or levels.
* `xtspj()`: split-panel jackknife of Dhaene and Jochmans (2015) for linear,
  probit, logit, Poisson, negative binomial, exponential, gamma, Weibull
  and user-written models with fixed effects; returns the estimated fixed
  effects; argument `alpha_vcov` selects the fixed effects at which the
  variance is evaluated.
* `predict()` method: linear predictions, residuals, unit-specific error
  components and scores.
* `serial_test()`, `overid_test()` and `hausman_test()`: Arellano-Bond
  test, Sargan-Hansen test and generalized Hausman test.
* Data set `abdata`.
