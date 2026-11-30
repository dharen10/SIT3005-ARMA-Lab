# SIT3005 Time Series and Forecasting Methods
# Interactive ARMA Laboratory, version 1.1
# Requires Shiny and base R (stats, graphics).
# Model convention: X_t = sum(phi_i X_{t-i}) + a_t + sum(theta_j a_{t-j}).
# Reference: https://otexts.com/fpp3/arima.html (sections 9.1, 9.3--9.6)
# Theoretical correlations: stats::ARMAacf; see ?ARMAacf.

library(shiny)

# ---- Model and simulation functions -----------------------------------------

trim_order <- function(x) {
  while (length(x) && tail(x, 1L) == 0) x <- head(x, -1L)
  x
}

root_status <- function(coefficients, tol = 1e-8) {
  coefficients <- trim_order(coefficients)
  roots <- if (length(coefficients)) polyroot(c(1, coefficients)) else complex()
  modulus <- Mod(roots)
  code <- if (any(modulus < 1 - tol)) "inside" else
    if (any(abs(modulus - 1) <= tol)) "boundary" else "outside"
  list(code = code, modulus = modulus)
}

model_spec <- function(model, phi1 = 0, phi2 = 0, theta1 = 0, theta2 = 0) {
  ar <- switch(model, "AR(1)" = phi1, "AR(2)" = c(phi1, phi2),
               "ARMA(1,1)" = phi1, numeric())
  ma <- switch(model, "MA(1)" = theta1, "MA(2)" = c(theta1, theta2),
               "ARMA(1,1)" = theta1, numeric())
  raw_ar <- root_status(-ar)
  raw_ma <- root_status(ma)
  # A common factor in ARMA(1,1) reduces the model to white noise.
  # Use the reduced stationary solution, not an arbitrary homogeneous solution.
  # Tolerance accounts for floating-point representation of slider values.
  cancelled <- model == "ARMA(1,1)" && abs(phi1 + theta1) < 1e-10 &&
    abs(phi1) > 1e-10
  effective_ar <- if (cancelled) numeric() else trim_order(ar)
  effective_ma <- if (cancelled) numeric() else trim_order(ma)
  list(model = model, ar = ar, ma = ma,
       effective_ar = effective_ar, effective_ma = effective_ma,
       ar_roots = raw_ar, ma_roots = raw_ma, cancelled = cancelled,
       stationary = cancelled || raw_ar$code == "outside",
       invertible = cancelled || raw_ma$code == "outside")
}

unit_path <- function(spec, n, seed, burn = 5000L) {
  # Always draw the same presample and in-sample standard normal shocks for a
  # fixed seed. Changing n extends the same sequence. Changing innovation
  # variance is handled by multiplying this entire path by sqrt(variance).
  # Stationary AR models use a long, finite burn-in (approximate initialization).
  # For unstable/unit-root AR models, start with two zero observations at t=0,-1
  # and draw the needed presample innovations normally. Do not burn in an
  # unstable process. Pure MA paths use the exact finite filter.
  n <- as.integer(n)
  burn <- as.integer(burn)
  end <- burn + n + 2L
  first <- burn + 3L
  # Preserve the caller's RNG state (including across independent Shiny sessions).
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  e <- rnorm(end)
  ar <- c(spec$effective_ar, rep(0, 2L - length(spec$effective_ar)))
  ma <- c(spec$effective_ma, rep(0, 2L - length(spec$effective_ma)))
  x <- numeric(end)
  start <- if (spec$stationary && length(spec$effective_ar)) 3L else first
  for (i in seq.int(start, end)) {
    x[i] <- ar[1L] * x[i - 1L] + ar[2L] * x[i - 2L] +
      e[i] + ma[1L] * e[i - 1L] + ma[2L] * e[i - 2L]
  }
  x[seq.int(first, end)]
}

safe_correlations <- function(compute, L) {
  ans <- tryCatch(suppressWarnings(as.numeric(compute())),
                  error = function(e) rep(NA_real_, L))
  if (length(ans) != L) return(rep(NA_real_, L))
  # Do not plot impossible values if numerical problems arise; only correct
  # negligible floating-point excursions outside [-1,1].
  ans[!is.finite(ans) | abs(ans) > 1 + 1e-7] <- NA_real_
  pmax(-1, pmin(1, ans))
}

sample_correlations <- function(x, L) {
  # Normalizing first avoids overflow in covariance calculations for explosive
  # paths. ACF/PACF are invariant under a nonzero scalar rescaling.
  if (!all(is.finite(x)) || max(abs(x)) == 0 || length(x) <= L) {
    return(list(acf = rep(NA_real_, L), pacf = rep(NA_real_, L)))
  }
  z <- x / max(abs(x))
  if (all(z == z[1L])) {
    return(list(acf = rep(NA_real_, L), pacf = rep(NA_real_, L)))
  }
  list(acf = safe_correlations(function() stats::acf(z, lag.max = L,
                 plot = FALSE, demean = TRUE)$acf[-1L], L),
       pacf = safe_correlations(function() stats::pacf(z, lag.max = L,
                 plot = FALSE)$acf, L))
}

theoretical_correlations <- function(spec, L) {
  if (!spec$stationary) {
    return(list(acf = rep(NA_real_, L), pacf = rep(NA_real_, L)))
  }
  ar <- spec$effective_ar
  ma <- spec$effective_ma
  if (!length(ar) && !length(ma)) {
    return(list(acf = rep(0, L), pacf = rep(0, L)))
  }
  list(acf = safe_correlations(function() stats::ARMAacf(ar = ar, ma = ma,
                 lag.max = L)[-1L], L),
       pacf = safe_correlations(function() stats::ARMAacf(ar = ar, ma = ma,
                 lag.max = L, pacf = TRUE), L))
}

# Closed-form marginal variance of the supported causal stationary models.
# The argument variance is the variance of the driving white noise, not its SD.
process_variance <- function(spec, variance) {
  if (!spec$stationary) return(NA_real_)
  ar <- spec$effective_ar
  ma <- spec$effective_ma
  p <- length(ar)
  q <- length(ma)
  if (p == 0L) return(variance * (1 + sum(ma^2)))
  if (p == 1L && q == 0L) return(variance / (1 - ar[1L]^2))
  if (p == 1L && q == 1L) {
    phi <- ar[1L]
    theta <- ma[1L]
    # Equivalent to (1 + theta^2 + 2*phi*theta)/(1 - phi^2).
    return(variance * (1 + (phi + theta)^2 / (1 - phi^2)))
  }
  if (p == 2L && q == 0L) {
    phi1 <- ar[1L]
    phi2 <- ar[2L]
    # Yule--Walker: gamma(0) = sigma^2 / (1 - phi1*rho1 - phi2*rho2).
    # Factored expression avoids subtracting nearly equal numbers at a boundary.
    return(variance * (1 - phi2) /
      ((1 + phi2) * (1 - phi2 - phi1) * (1 - phi2 + phi1)))
  }
  stop("Unsupported effective model in process_variance().")
}

# Native HTML subscripts avoid a MathJax dependency and support browser zoom.
model_equation <- function(spec) {
  symbol <- function(letter, lag = 0L) {
    tagList(letter, tags$sub(if (lag == 0L) "t" else paste0("t-", lag)))
  }
  pieces <- list(symbol("X"), " = ")
  first <- TRUE
  for (i in seq_along(spec$ar)) {
    coef <- spec$ar[i]
    if (coef == 0) next
    pieces <- c(pieces, list(if (coef < 0) {
      if (first) "\u2212" else " \u2212 "
    } else if (first) "" else " + ", sprintf("%.2f", abs(coef)), " ", symbol("X", i)))
    first <- FALSE
  }
  pieces <- c(pieces, list(if (first) "" else " + ", symbol("a")))
  for (i in seq_along(spec$ma)) {
    coef <- spec$ma[i]
    if (coef == 0) next
    pieces <- c(pieces, list(if (coef < 0) " \u2212 " else " + ",
                             sprintf("%.2f", abs(coef)), " ", symbol("a", i)))
  }
  do.call(tagList, pieces)
}

root_text <- function(roots) {
  if (!length(roots$modulus)) return("none (constant polynomial)")
  paste(formatC(sort(roots$modulus), format = "f", digits = 4), collapse = ", ")
}

ar_condition <- function(model) {
  switch(model,
    "AR(1)" = "-1 < \u03c6\u2081 < 1",
    "AR(2)" = paste0("-1 < \u03c6\u2082 < 1; \u03c6\u2081 + \u03c6\u2082 < 1; ",
                    "\u03c6\u2082 - \u03c6\u2081 < 1"),
    "ARMA(1,1)" = "-1 < \u03c6\u2081 < 1 (when there is no cancellation)",
    "Always stationary: a finite moving-average filter.")
}

ma_condition <- function(model) {
  switch(model,
    "MA(1)" = "-1 < \u03b8\u2081 < 1",
    "MA(2)" = paste0("-1 < \u03b8\u2082 < 1; \u03b8\u2081 + \u03b8\u2082 > -1; ",
                    "\u03b8\u2081 - \u03b8\u2082 < 1"),
    "ARMA(1,1)" = "-1 < \u03b8\u2081 < 1 (when there is no cancellation)",
    "No MA restriction.")
}

# ---- Plotting functions ------------------------------------------------------

sample_colour <- "#17456B"
theory_colour <- "#A13D16"

plot_style <- function() {
  par(mar = c(4.2, 5.2, 1.2, 1.1), mgp = c(2.9, 0.9, 0),
      cex.axis = 1.08, cex.lab = 1.15, col.axis = "#202830",
      col.lab = "#202830", las = 1, bg = "white", bty = "l")
}

plot_path <- function(x, y_limit) {
  plot_style()
  plot(seq_along(x), x, type = "n", xlab = "Time t", ylab = expression(X[t]),
       ylim = c(-y_limit, y_limit), yaxs = "i")
  grid(col = "#E1E6EA", lty = 1)
  abline(h = 0, col = "#66747F", lty = 2)
  lines(seq_along(x), x, col = sample_colour, lwd = 2)
  box(bty = "l")
}

# Actual correlations remain in [-1,1]; extra space is purely graphical.
plot_correlation <- function(sample, theory, show_sample, show_theory, y_label,
                             reference = NULL) {
  L <- length(sample)
  lag <- seq_len(L)
  i <- is.finite(sample) & show_sample
  j <- is.finite(theory) & show_theory
  overlay <- any(i) && any(j)
  plot_style()
  plot(lag, rep(0, L), type = "n", xlab = "Lag", ylab = y_label,
       ylim = c(-1.05, 1.05), xlim = c(0.5, L + 0.5),
       yaxs = "i", xaxs = "i", axes = FALSE)
  abline(h = c(-1, -0.5, 0.5, 1), col = "#DDE4E9", lty = 1)
  abline(h = 0, col = "#687681", lwd = 1.2)
  axis(1, at = sort(unique(c(1, seq(5, L, by = 5), L))))
  axis(2, at = seq(-1, 1, by = 0.5), las = 1)
  box(bty = "l")
  if (!is.null(reference) && any(i)) {
    abline(h = c(-reference, reference), col = "#626262", lty = 3, lwd = 1.6)
  }
  if (any(i)) {
    x <- lag - if (overlay) 0.15 else 0
    segments(x[i], 0, x[i], sample[i], col = sample_colour, lwd = 2.2)
    points(x[i], sample[i], col = sample_colour, pch = 16, cex = 0.7)
  }
  if (any(j)) {
    z <- lag + if (overlay) 0.15 else 0
    segments(z[j], 0, z[j], theory[j], col = theory_colour, lwd = 2, lty = 2)
    points(z[j], theory[j], col = theory_colour, pch = 1, lwd = 1.5, cex = 0.85)
  }
  if (!any(i) && !any(j)) {
    text(mean(lag), 0.35, "Correlations unavailable.", cex = 1)
  }
}

# ---- Display and exact-entry helpers -----------------------------------------

# Sliders retain the original 0.01 grid. Validate exact entry before updating
# the active sliders; no silent rounding of values outside that grid.
coefficient_limits <- c(phi1 = 2, phi2 = 1.5, theta1 = 2, theta2 = 1.5)
active_coefficients <- function(model) {
  switch(model, "AR(1)" = "phi1", "AR(2)" = c("phi1", "phi2"),
         "MA(1)" = "theta1", "MA(2)" = c("theta1", "theta2"),
         "ARMA(1,1)" = c("phi1", "theta1"))
}
valid_exact <- function(value, limit) {
  is.numeric(value) && length(value) == 1L && is.finite(value) &&
    abs(value) <= limit && abs(value - round(value, 2)) < 1e-9
}
coefficient_input <- function(id, label, short_label, value) {
  limit <- unname(coefficient_limits[id])
  tags$div(class = "coef-row",
    tags$div(class = "coef-slider",
      sliderInput(id, label, min = -limit, max = limit, value = value,
                  step = 0.01, ticks = FALSE, width = "100%")),
    tags$div(class = "coef-exact",
      numericInput(paste0(id, "_exact"), paste("Exact", short_label), value,
                   min = -limit, max = limit, step = 0.01, width = "100%")))
}

# For a nonstationary forward simulation there is no stationary theory to show.
# Fall back to sample display even when the user previously selected theory only.
correlation_display <- function(requested, stationary) {
  list(sample = !stationary || requested != "theory",
       theory = stationary && requested != "sample")
}

# ---- User interface ---------------------------------------------------------

ui <- fluidPage(
  tags$head(tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
    tags$style(HTML("
      body {font-size: 16px; color: #202830; background: #f5f7f9;}
      .container-fluid {max-width: 1600px; padding: 20px; margin: auto;}
      h1 {font-size: 30px; font-weight: 700; margin: 4px 0 7px; color: #17324c;}
      h2 {font-size: 21px; font-weight: 700; margin: 0 0 10px; color: #17324c;}
      h3 {font-size: 19px; font-weight: 700; margin: 0 0 6px; color: #17324c;}
      .eyebrow {font-size: 15px; font-weight: bold; letter-spacing: 0.05em; color: #17456b;}
      .subtitle {font-size: 16px; margin: 0 0 15px;}
      .well, .lab-card {background: white; border: 1px solid #d5dfe6;
        border-radius: 8px; box-shadow: none; padding: 16px; margin-bottom: 14px;}
      .well {padding: 15px;}
      .well hr {margin: 12px 0;}
      .well .form-group {margin-bottom: 10px;}
      .well .checkbox {margin: 7px 0;}
      .lab-card p:last-child {margin-bottom: 0;}
      .equation {font-size: 19px; font-weight: bold; line-height: 1.5; overflow-wrap: anywhere;}
      .status-line {margin: 5px 0; font-size: 16px;}
      .status-good {color: #115c40; font-weight: bold;}
      .status-warning {color: #9a3412; font-weight: bold;}
      .status-neutral {color: #354b5c; font-weight: bold;}
      .help-block, .muted-note {color: #485967; font-size: 14px; line-height: 1.45;}
      .model-meta {margin: 4px 0 8px; line-height: 1.45;}
      .model-status {display: grid; grid-template-columns: repeat(auto-fit, minmax(210px, 1fr)); gap: 0 14px;}
      .model-status p {margin: 0 0 5px;}
      .btn-primary {background: #17456b; border-color: #17456b; font-size: 16px;}
      .btn:focus, a:focus, input:focus, select:focus, summary:focus {outline: 3px solid #a13d16;}
      .irs-single, .irs-from, .irs-to {background: #17456b !important; font-size: 13px;}
      .irs-grid-text, .irs-min, .irs-max {color: #354b5c; font-size: 12px;}
      .coef-row {display: flex; align-items: flex-start; gap: 9px; flex-wrap: wrap;}
      .coef-slider {flex: 1 1 150px; min-width: 0;}
      .coef-exact {flex: 0 0 92px;}
      .coef-exact input {font-size: 16px; padding-left: 6px; padding-right: 4px;}
      .coef-exact label {font-size: 14px;}
      .sample-key {color: #17456b; font-weight: bold;}
      .theory-key {color: #a13d16; font-weight: bold;}
      .reference-key {color: #515151; font-weight: bold;}
      .plot-card {padding-bottom: 8px; min-width: 0;}
      .plot-legend {font-size: 14px; margin-bottom: 4px; line-height: 1.4;}
      .plot-note {margin: 4px 0;}
      .table {font-size: 15px;}
      summary {cursor: pointer; font-weight: bold; color: #17456b;}
      details {margin: 7px 0;}
      .table-scroll {overflow-x: auto;}
      @media (min-width: 768px) {
        .row > .col-sm-4 {position: sticky; top: 8px;}
        .row > .col-sm-4 > .well {max-height: calc(100vh - 16px); overflow-y: auto;}
      }
      @media (max-width: 767px) {
        .container-fluid {padding: 12px;} h1 {font-size: 25px;}
        .well, .lab-card {padding: 13px;}
      }
    "))),
  tags$div(class = "eyebrow", "SIT3005 | TIME SERIES AND FORECASTING METHODS"),
  tags$h1("Interactive ARMA Laboratory"),
  tags$p(class = "subtitle", "Explore how coefficients and white-noise variance affect the time series, ACF and PACF. | Version 1.1"),
  uiOutput("layout_style"),
  sidebarLayout(
    sidebarPanel(width = 4,
      tags$h2("1. Choose a model"),
      selectInput("model", "Model", choices = c("AR(1)", "AR(2)", "MA(1)",
                  "MA(2)", "ARMA(1,1)"), selected = "AR(1)"),
      checkboxInput("compact", "Compact plot view", FALSE),
      conditionalPanel("input.model == 'AR(1)' || input.model == 'AR(2)' || input.model == 'ARMA(1,1)'",
        coefficient_input("phi1", "AR coefficient \u03c6\u2081", "\u03c6\u2081", 0.6)),
      conditionalPanel("input.model == 'AR(2)'",
        coefficient_input("phi2", "AR coefficient \u03c6\u2082", "\u03c6\u2082", -0.5)),
      conditionalPanel("input.model == 'MA(1)' || input.model == 'MA(2)' || input.model == 'ARMA(1,1)'",
        coefficient_input("theta1", "MA coefficient \u03b8\u2081", "\u03b8\u2081", 0.5)),
      conditionalPanel("input.model == 'MA(2)'",
        coefficient_input("theta2", "MA coefficient \u03b8\u2082", "\u03b8\u2082", 0.3)),
      actionButton("apply_exact", "Apply exact values", class = "btn-default"),
      helpText("Move sliders for immediate updates, or enter values to two decimal places and click Apply."),
      tags$hr(),
      tags$h2("2. Simulation settings"),
      sliderInput("variance", tagList("Innovation variance ", "\u03c3", tags$sub("a"), tags$sup("2")),
                  min = 0.25, max = 4, value = 1, step = 0.25, ticks = FALSE),
      sliderInput("n", "Number of observations", min = 50, max = 500,
                  value = 200, step = 50, ticks = FALSE),
      sliderInput("lags", "Maximum lag", min = 5, max = 40, value = 20, step = 1, ticks = FALSE),
      selectInput("correlation_mode", "ACF and PACF display",
                  choices = c("Sample and theoretical" = "both", "Sample only" = "sample",
                              "Theoretical only" = "theory"), selected = "both"),
      checkboxInput("lock_y", "Keep time series y-axis fixed when changing variance", TRUE),
      checkboxInput("white_noise_ref", "Show white-noise reference limits", FALSE),
      actionButton("new_path", "Generate new realization", class = "btn-primary"),
      tags$p(style = "margin-top: 8px;", textOutput("seed_label", inline = TRUE)),
      tags$details(tags$summary("How the simulation works"),
        tags$p(class = "muted-note", "The same standardized random shocks are retained as you change sliders. Use the button to draw a different realization.")),
      tags$hr(),
      tags$details(tags$summary("Suggested examples"),
        tags$p("AR(1): compare 0.6, -0.6, 0.99, 1 and 1.05."),
        tags$p("AR(2): (1.2, -0.8) gives damped oscillations; compare (1.2, -0.21), (1.2, -0.20) and (1.2, 0.30)."),
        tags$p("MA(1): compare 0.5 and 2. Both are stationary, but only the first is invertible."),
        tags$p("MA(2): compare (0.5, 0.3) and (1.5, 0.2). Both are stationary; the second is non-invertible."),
        tags$p("ARMA(1,1): try (0.6, -0.6) for cancellation."),
        tags$p("For any fixed model, sample size and seed, change the innovation variance from 1 to 4."))
    ),
    mainPanel(width = 8,
      tags$section(class = "lab-card", `aria-label` = "Current model and conditions",
        tags$h2("Current model"),
        tags$div(class = "equation", uiOutput("equation")),
        tags$div(class = "model-meta", uiOutput("variance_summary")),
        uiOutput("status")),
      tags$div(id = "plot-grid",
        tags$section(id = "time-card", class = "lab-card plot-card",
          tags$h2("Time series"),
          plotOutput("time_plot", height = "290px"),
          tags$p(class = "muted-note plot-note", textOutput("axis_note", inline = TRUE))),
        tags$section(id = "acf-card", class = "lab-card plot-card",
          tags$h2("Autocorrelation function (ACF)"),
          uiOutput("acf_legend"),
          plotOutput("acf_plot", height = "270px")),
        tags$section(id = "pacf-card", class = "lab-card plot-card",
          tags$h2("Partial autocorrelation function (PACF)"),
          uiOutput("pacf_legend"),
          plotOutput("pacf_plot", height = "270px"))),
      tags$section(class = "lab-card",
        tags$h2("Interpretation"),
        uiOutput("correlation_note"),
        uiOutput("interpretation"),
        tags$p(class = "muted-note", "Lag 0 is omitted from the ACF (its value is 1). When both curves are shown, stems are offset slightly for visibility. The small padding beyond -1 and 1 prevents marker clipping; correlation values remain between -1 and 1."),
        tags$details(tags$summary("Show numerical ACF and PACF values"),
          tags$div(class = "table-scroll", tableOutput("values")))),
      tags$section(class = "lab-card",
        tags$details(tags$summary("Model conventions and references"),
          tags$p("Zero-intercept models; independent Gaussian white-noise inputs. For non-invertible models, the driving white noise need not equal the one-step-ahead linear prediction error. MA coefficients use the plus-sign convention of R and Hyndman & Athanasopoulos. For a minus-sign MA convention, reverse the signs of the MA coefficients."),
          tags$p("Stationarity refers to the usual causal ARMA solution after removing common AR and MA factors. Stationary AR models use a 5,000-observation burn-in to approximate stationary initialization; nonstationary examples are forward simulations from zero initial observations. Noncausal stationary solutions are not considered."),
          tags$p("Sample ACF and PACF are descriptive for any finite path, not tests of stationarity. The optional dotted lines are approximate pointwise 95% white-noise reference limits, not general confidence intervals for ARMA correlations, not simultaneous limits, and not tests of stationarity. They are disabled by default and omitted for nonstationary forward simulations or theory-only display."),
          tags$p(tags$a(href = "https://otexts.com/fpp3/arima.html", target = "_blank", rel = "noopener noreferrer",
                       "Hyndman & Athanasopoulos (2021), Forecasting: Principles and Practice, 3rd ed., Chapter 9")),
          tags$p(tags$a(href = "https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ARMAacf.html", target = "_blank", rel = "noopener noreferrer",
                       "R documentation: ARMAacf (theoretical ACF/PACF)")),
          tags$p(tags$a(href = "https://stat.ethz.ch/R-manual/R-devel/library/stats/html/plot.acf.html", target = "_blank", rel = "noopener noreferrer",
                       "R documentation: plot.acf (reference limits and cautions)"))))
    )
  )
)

# ---- Reactive server --------------------------------------------------------

server <- function(input, output, session) {
  seed <- reactiveVal(3005L)
  observeEvent(input$new_path, { seed(isolate(seed()) + 1L) })

  # Slider changes synchronize the numeric entry. Exact entries are drafts
  # until Apply is clicked; only the sliders drive the model and simulation.
  for (id in names(coefficient_limits)) local({
    key <- id
    observeEvent(input[[key]], {
      value <- input[[key]]
      if (!isTRUE(all.equal(value, input[[paste0(key, "_exact")]]))) {
        updateNumericInput(session, paste0(key, "_exact"), value = value)
      }
    }, ignoreInit = TRUE)
  })
  observeEvent(input$apply_exact, {
    keys <- active_coefficients(input$model)
    values <- lapply(keys, function(key) input[[paste0(key, "_exact")]])
    ok <- vapply(seq_along(keys), function(i) {
      valid_exact(values[[i]], coefficient_limits[[keys[i]]])
    }, logical(1))
    if (!all(ok)) {
      showNotification("Enter valid coefficients within the slider limits, with at most two decimal places.",
                       type = "error", duration = 6)
      return()
    }
    for (i in seq_along(keys)) {
      key <- keys[i]
      value <- round(values[[i]], 2)
      updateSliderInput(session, key, value = value)
      updateNumericInput(session, paste0(key, "_exact"), value = value)
    }
  })

  spec <- reactive({
    req(input$model, input$phi1, input$phi2, input$theta1, input$theta2)
    model_spec(input$model, input$phi1, input$phi2, input$theta1, input$theta2)
  })
  # The variance, display settings and maximum lag are not dependencies of this path.
  path <- reactive({
    req(input$n)
    unit_path(spec(), n = input$n, seed = seed())
  })
  sc <- reactive({ sample_correlations(path(), as.integer(input$lags)) })
  tc <- reactive({ theoretical_correlations(spec(), as.integer(input$lags)) })
  display <- reactive({
    req(input$correlation_mode)
    correlation_display(input$correlation_mode, spec()$stationary)
  })
  reference <- reactive({
    if (isTRUE(input$white_noise_ref) && spec()$stationary && display()$sample)
      1.96 / sqrt(input$n) else NULL
  })

  # The same plot outputs are used in either layout. CSS controls their actual
  # container sizes; Shiny renderPlot uses those dimensions and redraws on resize.
  output$layout_style <- renderUI({
    if (isTRUE(input$compact)) tags$style(HTML("
      #time_plot {height: 220px !important;}
      #acf_plot, #pacf_plot {height: 230px !important;}
      #plot-grid {display: grid; grid-template-columns: minmax(0,1fr); gap: 12px; margin-bottom: 14px;}
      #plot-grid > .lab-card {margin-bottom: 0; padding: 10px;}
      #plot-grid h2 {font-size: 19px;}
      @media (min-width: 1250px) {
        #plot-grid {grid-template-columns: repeat(2, minmax(0,1fr));}
        #time-card {grid-column: 1 / -1;}
      }
    "))
  })
  outputOptions(output, "layout_style", suspendWhenHidden = FALSE)

  output$seed_label <- renderText(paste("Seed:", seed()))
  output$equation <- renderUI(model_equation(spec()))
  output$variance_summary <- renderUI({
    v <- input$variance
    pv <- process_variance(spec(), v)
    tagList(
      tags$div(class = "muted-note", "a", tags$sub("t"), " iid N(0, ",
               sprintf("%.2f", v), "); innovation SD = ", sprintf("%.3f", sqrt(v)), "."),
      tags$div(tags$strong("Theoretical process variance: "),
               "Var(X", tags$sub("t"), ") = ",
               if (is.finite(pv)) format(pv, digits = 6, trim = TRUE)
               else "not applicable to the nonstationary forward simulation"))
  })
  output$status <- renderUI({
    s <- spec()
    stationary_text <- if (s$cancelled) "Stationary: reduced white noise" else
      if (s$stationary && !length(s$effective_ar)) "Stationary (finite MA / white noise)" else
      if (s$stationary) "Stationary (causal)" else
      if (s$ar_roots$code == "boundary") "Nonstationary forward model: unit root" else
        "Nonstationary forward model: explosive AR root"
    invertible_text <- if (s$cancelled) "Invertible: reduced white noise" else
      if (!length(s$ma)) "No MA restriction" else
      if (s$invertible) "Invertible" else
      if (s$ma_roots$code == "boundary") "Non-invertible (unit-circle MA root)" else "Non-invertible"
    status_class <- function(ok) if (ok) "status-good" else "status-warning"
    tagList(
      tags$div(class = "model-status",
        tags$div(
          tags$div(class = "status-line", "Stationarity: ",
            tags$span(class = status_class(s$stationary), stationary_text)),
          if (!s$cancelled && length(s$ar)) tags$p(class = "muted-note", ar_condition(s$model))),
        tags$div(
          tags$div(class = "status-line", "Invertibility: ",
            tags$span(class = if (!length(s$ma) && !s$cancelled) "status-neutral" else
                        status_class(s$invertible), invertible_text)),
          if (!s$cancelled && length(s$ma)) tags$p(class = "muted-note", ma_condition(s$model)))),
      if (s$cancelled) tags$p(class = "muted-note", "Common factor: \u03b8\u2081 = -\u03c6\u2081. The app uses the reduced solution X", tags$sub("t"), " = a", tags$sub("t"), ". Root moduli below refer to the original, nonminimal representation."),
      tags$details(tags$summary("Show characteristic root moduli"),
        tags$p(style = "margin-top: 8px;", "AR polynomial 1 - \u03c6\u2081z - \u03c6\u2082z\u00b2: ", root_text(s$ar_roots)),
        tags$p("MA polynomial 1 + \u03b8\u2081z + \u03b8\u2082z\u00b2: ", root_text(s$ma_roots)),
        tags$p(class = "muted-note", "After cancellation, AR roots must have modulus strictly greater than 1 for causal stationarity, and MA roots must have modulus strictly greater than 1 for invertibility.")))
  })

  output$time_plot <- renderPlot({
    x <- path() * sqrt(input$variance)
    validate(need(all(is.finite(x)), "The path exceeds numerical limits. Reduce coefficients or sample size."))
    # Fixed across changes in variance alone; other sliders can change the scale.
    y_limit <- if (isTRUE(input$lock_y)) max(abs(path())) * sqrt(4) else max(abs(x))
    y_limit <- max(y_limit * 1.07, 1e-8)
    plot_path(x, y_limit)
  }, alt = function() paste("Simulated", input$model, "time series,", input$n,
     "observations, innovation variance", input$variance, "."), execOnResize = TRUE)

  output$axis_note <- renderText({
    if (isTRUE(input$lock_y)) "Vertical scale fixed across changes in variance only."
    else "Vertical scale adjusts to the current realization."
  })

  # Legend matches the values actually displayed in each plot, including
  # sample-only fallback for nonstationary examples and numerical failures.
  plot_legend <- function(kind) {
    d <- display()
    has_sample <- d$sample && any(is.finite(sc()[[kind]]))
    has_theory <- d$theory && any(is.finite(tc()[[kind]]))
    keys <- list()
    if (has_sample) keys <- c(keys, list(tags$span(class = "sample-key", "Sample: solid / filled circles")))
    if (has_theory) keys <- c(keys, list(tags$span(class = "theory-key", "Theory: dashed / open circles")))
    if (has_sample && !is.null(reference())) keys <- c(keys,
      list(tags$span(class = "reference-key", "White-noise reference: dotted")))
    if (!length(keys)) keys <- list("No correlation values available for the selected display.")
    separated <- list(keys[[1L]])
    if (length(keys) > 1L) for (k in seq.int(2L, length(keys))) separated <- c(separated, list(" | ", keys[[k]]))
    tags$div(class = "plot-legend", do.call(tagList, separated),
      if (!spec()$stationary) tags$div(class = "muted-note", "Nonstationary forward path: sample only; stationary theory is not applicable."),
      if (has_sample && !is.null(reference())) tags$div(class = "muted-note", "Pointwise white-noise limits, not general ARMA confidence intervals."))
  }
  output$acf_legend <- renderUI(plot_legend("acf"))
  output$pacf_legend <- renderUI(plot_legend("pacf"))
  output$acf_plot <- renderPlot({
    d <- display()
    plot_correlation(sc()$acf, tc()$acf, d$sample, d$theory, "ACF", reference())
  }, alt = "Autocorrelations at positive lags. See the legend and numerical table for displayed values.", execOnResize = TRUE)
  output$pacf_plot <- renderPlot({
    d <- display()
    plot_correlation(sc()$pacf, tc()$pacf, d$sample, d$theory, "PACF", reference())
  }, alt = "Partial autocorrelations at positive lags. See the legend and numerical table for displayed values.", execOnResize = TRUE)

  output$interpretation <- renderUI({
    s <- spec()
    p <- length(s$effective_ar)
    q <- length(s$effective_ma)
    shape <- if (!s$stationary) {
      "This forward recursion does not define a causal stationary process. Sample ACF and PACF are descriptive only: slow or rapid ACF decay and an apparent PACF cutoff do not establish stationarity."
    } else if (p == 0 && q == 0) {
      "The effective model is white noise. The theoretical ACF and PACF are zero at every positive lag."
    } else if (q == 0) {
      paste0("The effective AR(", p, ") model has a theoretical PACF that is zero after lag ", p,
             ". Its ACF decays, possibly with oscillations. The sample PACF need not be exactly zero after that lag.")
    } else if (p == 0) {
      paste0("The effective MA(", q, ") model has a theoretical ACF that is zero after lag ", q,
             ". Its PACF generally tails off. Changing invertibility does not change stationarity of a finite MA process.")
    } else {
      "For a minimal stationary ARMA(1,1) model, the theoretical ACF and PACF generally tail off. Exact common-factor cancellation gives white noise."
    }
    tagList(tags$p(shape),
      tags$p("Changing only the innovation variance rescales the same time series but leaves sample and, where applicable, theoretical correlations unchanged."),
      tags$p("A stationary model close to a unit root can look highly persistent. The root condition, not the appearance of a single plot, establishes causal stationarity."))
  })

  output$correlation_note <- renderUI({
    s <- spec()
    sample <- sc()
    theory <- tc()
    d <- display()
    messages <- c(
      if (!s$stationary && input$correlation_mode == "theory") "Theoretical-only selection is unavailable for this nonstationary forward simulation; sample plots are displayed instead.",
      if (d$sample && (anyNA(sample$acf) || anyNA(sample$pacf))) "Some sample correlations are unavailable due to numerical limits or a degenerate path.",
      if (d$theory && (anyNA(theory$acf) || anyNA(theory$pacf))) "Some theoretical correlations are numerically unavailable for these coefficients.",
      if (!is.null(reference())) sprintf("Dotted lines: approximate pointwise 95%% white-noise reference limits (+/- %.3f). These are not general ARMA confidence intervals or stationarity tests.", reference()),
      if (isTRUE(input$white_noise_ref) && is.null(reference())) "White-noise reference limits are omitted for nonstationary forward paths and theoretical-only plots."
    )
    if (length(messages)) tags$div(class = "muted-note", lapply(messages, tags$p))
  })

  output$values <- renderTable({
    a <- sc()
    b <- tc()
    d <- display()
    tab <- data.frame(Lag = seq_len(input$lags), check.names = FALSE)
    if (d$sample) {
      tab[["Sample ACF"]] <- a$acf
      tab[["Sample PACF"]] <- a$pacf
    }
    if (d$theory) {
      tab[["Theory ACF"]] <- b$acf
      tab[["Theory PACF"]] <- b$pacf
    }
    tab
  }, digits = 3, striped = TRUE, bordered = TRUE, rownames = FALSE, na = "NA")
}

# ---- Optional numerical checks (run from the R console after sourcing) -------

check_arma_lab <- function() {
  near <- function(x, y) isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = 1e-9))
  L <- 10L
  a <- model_spec("AR(1)", phi1 = 0.6)
  b <- model_spec("AR(2)", phi1 = 1.2, phi2 = -0.8)
  m <- model_spec("MA(1)", theta1 = 0.5)
  m_bad <- model_spec("MA(1)", theta1 = 2)
  m2 <- model_spec("MA(2)", theta1 = 0.5, theta2 = 0.3)
  mix <- model_spec("ARMA(1,1)", phi1 = 0.6, theta1 = 0.5)
  cancel <- model_spec("ARMA(1,1)", phi1 = 1.2, theta1 = -1.2)
  unit <- model_spec("AR(1)", phi1 = 1)
  explosive <- model_spec("AR(1)", phi1 = 1.05)
  stopifnot(a$stationary, b$stationary, m$stationary, m$invertible,
            m_bad$stationary, !m_bad$invertible,
            m2$stationary, m2$invertible, mix$stationary, mix$invertible, cancel$cancelled, cancel$stationary,
            cancel$invertible, !unit$stationary, unit$ar_roots$code == "boundary",
            !explosive$stationary, explosive$ar_roots$code == "inside",
            !model_spec("AR(2)", phi1 = 1.3, phi2 = 0.2)$stationary,
            !model_spec("MA(2)", theta1 = 0, theta2 = 1)$invertible)
  ca <- theoretical_correlations(a, L)
  cb <- theoretical_correlations(b, L)
  cm <- theoretical_correlations(m, L)
  cm_bad <- theoretical_correlations(m_bad, L)
  cm2 <- theoretical_correlations(m2, L)
  cx <- theoretical_correlations(mix, L)
  cc <- theoretical_correlations(cancel, L)
  rho1_mix <- (0.6 + 0.5) * (1 + 0.6 * 0.5) / (1 + 0.5^2 + 2 * 0.6 * 0.5)
  g0 <- 1 + 0.5^2 + 0.3^2
  stopifnot(near(ca$acf, 0.6^seq_len(L)), near(ca$pacf, c(0.6, rep(0, L - 1L))),
            near(cb$pacf, c(1.2 / (1 + 0.8), -0.8, rep(0, L - 2L))),
            near(cm$acf, c(0.5 / 1.25, rep(0, L - 1L))),
            near(cm_bad$acf, cm$acf), near(cm_bad$pacf, cm$pacf),
            near(cm2$acf, c((0.5 + 0.5 * 0.3) / g0, 0.3 / g0, rep(0, L - 2L))),
            near(cx$acf, rho1_mix * 0.6^(seq_len(L) - 1L)),
            near(cc$acf, rep(0, L)), near(cc$pacf, rep(0, L)),
            all(is.na(theoretical_correlations(unit, L)$acf)))
  x <- unit_path(a, 100L, 3005L)
  stopifnot(identical(x, unit_path(a, 200L, 3005L)[1:100]),
            identical(x, unit_path(a, 100L, 3005L)),
            !identical(x, unit_path(a, 100L, 3006L)),
            near(sample_correlations(x, L)$acf, sample_correlations(2 * x, L)$acf),
            near(sample_correlations(x, L)$pacf, sample_correlations(2 * x, L)$pacf))
  # Verify same in-sample innovations for the random walk and white noise.
  wn <- model_spec("AR(1)", phi1 = 0)
  w <- unit_path(wn, 100L, 3005L)
  rw <- unit_path(unit, 100L, 3005L)
  stopifnot(near(diff(c(0, rw)), w), near(unit_path(cancel, 100L, 3005L), w),
            all(is.finite(unit_path(model_spec("AR(2)", phi1 = 2, phi2 = 1.5), 500L, 3005L))))
  # Version 1.1: exact boundaries, non-invertibility, reduced orders,
  # closed-form marginal variance, display policy and valid exact inputs.
  ar2_near <- model_spec("AR(2)", phi1 = 1.2, phi2 = -0.21)
  ar2_unit <- model_spec("AR(2)", phi1 = 1.2, phi2 = -0.20)
  ar2_bad <- model_spec("AR(2)", phi1 = 1.2, phi2 = 0.30)
  ma2_bad <- model_spec("MA(2)", theta1 = 1.5, theta2 = 0.2)
  ma1_unit <- model_spec("MA(1)", theta1 = 1)
  cancel_stable <- model_spec("ARMA(1,1)", phi1 = 0.6, theta1 = -0.6)
  reduced_ar <- model_spec("ARMA(1,1)", phi1 = 0.6, theta1 = 0)
  reduced_ma <- model_spec("ARMA(1,1)", phi1 = 0, theta1 = 0.5)
  stopifnot(ar2_near$stationary,
            !ar2_unit$stationary, ar2_unit$ar_roots$code == "boundary",
            !ar2_bad$stationary, ar2_bad$ar_roots$code == "inside",
            ma2_bad$stationary, !ma2_bad$invertible,
            ma1_unit$stationary, !ma1_unit$invertible,
            ma1_unit$ma_roots$code == "boundary",
            all(is.finite(theoretical_correlations(ma2_bad, L)$acf)),
            all(is.finite(theoretical_correlations(ma2_bad, L)$pacf)),
            all(is.na(theoretical_correlations(ar2_unit, L)$acf)),
            all(is.na(theoretical_correlations(ar2_bad, L)$pacf)),
            cancel_stable$cancelled,
            near(unit_path(cancel_stable, 100L, 3005L), w),
            near(theoretical_correlations(reduced_ar, L)$acf, ca$acf),
            near(theoretical_correlations(reduced_ma, L)$pacf, cm$pacf))
  stopifnot(near(process_variance(a, 1), 1.5625),
            near(process_variance(b, 1), 5),
            near(process_variance(m, 1), 1.25),
            near(process_variance(m2, 1), 1.34),
            near(process_variance(mix, 1), 1.85 / 0.64),
            near(process_variance(cancel, 1), 1),
            near(process_variance(reduced_ar, 1), process_variance(a, 1)),
            near(process_variance(reduced_ma, 1), process_variance(m, 1)),
            near(process_variance(a, 4), 4 * process_variance(a, 1)),
            is.na(process_variance(ar2_unit, 1)),
            is.na(process_variance(explosive, 1)))
  for (s in list(a, b, m, m2, mix, ma2_bad, ar2_near, ar2_unit, ar2_bad, cancel_stable)) {
    path_s <- unit_path(s, 400L, 3005L)
    c1 <- sample_correlations(path_s, L)
    c4 <- sample_correlations(sqrt(4) * path_s, L)
    stopifnot(all(is.finite(path_s)), all(is.finite(c1$acf)),
              all(is.finite(c1$pacf)),
              near(c1$acf, c4$acf), near(c1$pacf, c4$pacf))
  }
  stopifnot(valid_exact(-0.20, 1.5), valid_exact(1, 2), valid_exact(0, 2),
            !valid_exact(1.51, 1.5), !valid_exact(0.123, 2),
            !valid_exact(NA_real_, 2), !valid_exact(NULL, 2),
            identical(correlation_display("both", TRUE), list(sample = TRUE, theory = TRUE)),
            identical(correlation_display("sample", TRUE), list(sample = TRUE, theory = FALSE)),
            identical(correlation_display("theory", TRUE), list(sample = FALSE, theory = TRUE)),
            identical(correlation_display("theory", FALSE), list(sample = TRUE, theory = FALSE)))
  message("SIT3005 numerical checks passed (version 1.1).")
  invisible(TRUE)
}

shinyApp(ui, server)
