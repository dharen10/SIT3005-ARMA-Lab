SIT3005 — Interactive ARMA Laboratory (version 1.1)

QUICK START
1. Extract the ZIP into a NEW folder. Keep your working Version 1.0 intact.
2. Open app.R from the new folder in RStudio. Shiny is the only non-base
   package required. If needed, run install.packages("shiny") once.
3. To run the expanded numerical checks, set the working directory to
   the new folder, then run:
     source("app.R", encoding = "UTF-8")
     check_arma_lab()
     sessionInfo()
   Expected completion message (not an observed v1.1 R result):
     SIT3005 numerical checks passed (version 1.1).
4. Click Run App in RStudio, or run shiny::runApp(".") from the new folder.
   Select Open in Browser for a larger teaching display.

NEW CONTROLS
* Sliders retain their original ranges and increments (0.01 for coefficients).
  Moving a slider immediately updates the model and its numeric field.
  To enter exact coefficients, type the values in the adjacent fields and
  CLICK Apply exact values. This applies all currently visible coefficients.
  Values must be on the existing two-decimal grid and within its ranges.
  The displayed model is driven by the applied slider values, not drafts.
* ACF and PACF display: Sample and theoretical, Sample only, Theoretical only.
  For nonstationary forward simulations the app always shows sample values;
  legends explain why stationary theory is not available.
* Compact plot view: on sufficiently wide screens (1250 CSS pixels or wider),
  place ACF and PACF side by side below the time series. On narrower screens,
  plots remain stacked. The large stacked layout is the default. Actual
  visibility of all three plots depends on browser height and zoom.
* White-noise reference limits: optional dotted lines at +/-1.96/sqrt(n).
  Disabled by default; shown only for stationary models with sample display.
  These are approximate pointwise reference limits under white noise, not
  general confidence intervals, simultaneous limits, or tests of stationarity.
* Theoretical process variance is displayed for causal stationary models.
  The driving white-noise variance slider is distinct from process variance.
* The numeric table, root moduli, examples and references can be expanded.

TARGETED FINAL BROWSER CHECKS
These are complementary to the numerical self-checks; they check UI behavior.
1. With AR(2), type phi1=1.20 and phi2=-0.20, click Apply exact values.
   Expect a unit-root warning, no stationary theoretical correlations, and
   sample-only legends. Change phi2 to -0.21: expect causal stationarity and
   theoretical curves again. Verify that typed and slider values agree.
2. For MA(1), type theta1=1.50 (not the variance), click Apply. Expect
   stationary but non-invertible, with theoretical ACF at lag 1 = 1.5/3.25.
   Try MA(2), theta1=1.50 and theta2=0.20: also stationary/non-invertible.
3. For ARMA(1,1), apply phi1=0.60 and theta1=-0.60. Expect reduced white noise
   with zero theoretical correlations at all positive lags. With AR(1),
   phi1=0.60 and innovation variance 1, expect process variance 1.5625;
   changing innovation variance to 4 should give process variance 6.25.
   Keep the seed, sample size and fixed y-axis setting unchanged: the series
   doubles in amplitude and both sample and theoretical correlations remain
   unchanged. Test Generate new realization to change the seed/path.
4. Test each display choice, toggle Compact plot view, and check the markers
   near +/-1 using AR(1) phi1=0.99 or -0.99. Check the optional reference
   limits, the numerical table, and plot readability at browser zoom levels
   appropriate for your students. No lag-zero spike should appear.

MODEL CONVENTIONS AND LIMITATIONS
X_t = sum(phi_i X_{t-i}) + a_t + sum(theta_j a_{t-j}), with independent
Gaussian driving white noise a_t of mean zero and variance sigma_a^2 > 0.
This follows the plus-sign MA convention in R and Hyndman & Athanasopoulos.
If course notes use a minus-sign MA convention, reverse those MA coefficients.
There is no intercept. For non-invertible models, the driving white noise
need not be the one-step-ahead linear prediction error.

The root condition refers to the causal solution, after common-factor
cancellation. Stationary AR models use a 5,000-observation burn-in (an
approximation, not exact stationary initialization); MA filters use actual
presample shocks. Unstable and unit-root cases are forward recursions from
zero initial X values and normally distributed presample white-noise inputs.
Noncausal stationary solutions are not considered. Sample ACF and PACF are
merely descriptive for nonstationary forward paths. They do not establish
stationarity. Theoretical correlations are computed using stats::ARMAacf.

Both correlation plots omit lag zero, retain labelled ticks from -1 to 1,
and add plotting space to +/-1.05 solely to prevent marker clipping. True
correlation values cannot exceed one in absolute value. The time-series axis
can be fixed across variance changes alone, but may change with other inputs.

SHARING WITH STUDENTS (AFTER LOCAL TESTING)
For a hosted app, create an account at https://www.shinyapps.io/, install
rsconnect, connect your account in RStudio and publish the app folder.
Check the service's current limits for simultaneous student use.
Official guide: https://shiny.posit.co/r/articles/share/shinyapps/

Alternatively, export a browser-only version via Shinylive:
  install.packages("shinylive")
  shinylive::export("SIT3005_ARMA_Lab_v1.1", "site")
Run the export from the parent directory of the extracted application folder.
Preview using httpuv::runStaticServer("site") and then deploy to static
hosting such as GitHub Pages. Additional deployment and browser testing is
needed. A hosted URL is not included in this archive.
Guide: https://posit-dev.github.io/r-shinylive/

REFERENCES
Hyndman, R. J. and Athanasopoulos, G. (2021). Forecasting: Principles and
Practice, 3rd ed., OTexts. Chapter 9; Section 2.9 for white-noise limits.
https://otexts.com/fpp3/arima.html
https://otexts.com/fpp3/wn.html
R stats::ARMAacf documentation, based on Brockwell & Davis (1991),
Time Series: Theory and Methods, 2nd ed., Springer, section 3.3.
https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ARMAacf.html
R stats::plot.acf documentation (caution on white-noise limits).
https://stat.ethz.ch/R-manual/R-devel/library/stats/html/plot.acf.html
Posit Shiny reference: https://shiny.posit.co/r/reference/shiny/latest/

VERIFICATION STATUS
Version 1.0 passed the user's R numerical self-checks and the initial
screenshot checks. Version 1.1 retains the original model specification,
root checks, simulation and sample/theoretical correlation functions
verbatim, as well as the original numerical test statements. A separate
marginal variance function and additional self-checks were added. Independent
Python state-space covariance calculations agree with the new AR(2) formula
at all 39,601 causal stationary grid points and the ARMA(1,1) formula at all
79,799 grid points with stationary AR coefficients (unit driving variance).
The AR/MA variance formulas follow standard Yule-Walker and finite-filter
identities. Static review and a lexical delimiter check are not execution.
R and Shiny were unavailable in the revision environment; the new R code,
expanded self-checks and browser interface have NOT been run. Local R tests
and browser checks above are required before publishing.
