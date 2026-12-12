---
title: "Problem 2 - Expanding on waldCI"
format: html
engine: knitr
---

## a) Write a class

```{r}
source("waldCI-class.R")

setClass(
  "bootstrapWaldCI",
  contains = "waldCI",
  slots = c(
    data = "data.frame",
    statistic = "function",
    reps = "integer",
    compute = "character"
  )
)

makeBootstrapCI <- function(statistic, data, reps = 1000L, level = 0.95,
                            compute = c("serial", "parallel")) {
  compute <- match.arg(compute) 
  # At least two bootstrap estimates are eeded to calculate their SD


  stopifnot(
    is.function(statistic),
    is.data.frame(data),
    nrow(data) > 0L,
    finiteScalar(reps),
    reps >= 2,
    reps <= .Machine$integer.max,
    reps == floor(reps),
    isTRUE(checkLevel(level))
  )

  reps <- as.integer(reps)
  estimate <- statistic(data)
  stopifnot(finiteScalar(estimate))

  # A common starting seed gives both methods the same bootstrap samples
  seeds <- sample.int(.Machine$integer.max, reps)

  one_draw <- function(seed) {
    set.seed(seed)
    rows <- sample.int(nrow(data), size = nrow(data), replace = TRUE)
    statistic(data[rows, , drop = FALSE])
  }

  if (compute == "serial") {
    draws <- lapply(seeds, one_draw)
  } else {
    # Forked parallel processing on macOS or Linux.
    draws <- parallel::mclapply(
      seeds, one_draw, mc.cores = 2L, mc.set.seed = FALSE
    )
  }

  if (!all(vapply(draws, finiteScalar, logical(1)))) {
    stop("The statistic must return one finite number for every bootstrap sample.")
  }

  # Center the interval at the original estimate and use the bootstrap SE
  bootstrap_se <- sd(unlist(draws, use.names = FALSE))
  parent <- makeWaldCI(level = level, mean = estimate, sterr = bootstrap_se)

  new(
    "bootstrapWaldCI", parent,
    data = data, statistic = statistic, reps = reps, compute = compute
  )
}

setGeneric("rebootstrap", function(x) standardGeneric("rebootstrap"))

setMethod("rebootstrap", "bootstrapWaldCI", function(x) {
  makeBootstrapCI(
    statistic = x@statistic,
    data = x@data,
    reps = x@reps,
    level = level(x),
    compute = x@compute
  )
})
```

## b) Bootstrap the mean of y

```{r}
set.seed(506)

ci1 <- makeBootstrapCI(function(x) mean(x$y),
                       ggplot2::diamonds,
                       reps = 1000)
ci1
rebootstrap(ci1)
```

```{r}
compare_times <- function(statistic, data, trials = 3L) {
  force(data)
  modes <- c("serial", "parallel")
  elapsed <- matrix(
    NA_real_, nrow = trials, ncol = 2L,
    dimnames = list(NULL, modes)
  )

  for (i in seq_len(trials)) {
    # Alternate which method runs first.
    run_order <- if (i %% 2L == 1L) modes else rev(modes)

    for (mode in run_order) {
      set.seed(506L + i)
      elapsed[i, mode] <- system.time(
        makeBootstrapCI(statistic, data, reps = 1000L, compute = mode)
      )[["elapsed"]]
    }
  }

  data.frame(
    method = modes,
    median_seconds = unname(apply(elapsed, 2, median))
  )
}

timing_comment <- function(results) {
  times <- setNames(results$median_seconds, results$method)
  difference <- times[["serial"]] - times[["parallel"]]

  if (difference == 0) {
    return("Both methods had the same median elapsed time.")
  }

  faster <- if (difference > 0) "Parallel" else "Serial"
  sprintf("%s execution was faster by %.3f seconds in median elapsed time.",
          faster, abs(difference))
}

diamonds_times <- compare_times(function(x) mean(x$y), ggplot2::diamonds)

knitr::kable(
  diamonds_times,
  col.names = c("Method", "Median elapsed time (seconds)"),
  digits = 3
)
```

`r timing_comment(diamonds_times)` Each replicate resample the rows of `diamonds` and computes one mean. The parallel timing includes starting two workers and collecting their results.

## 3. Bootstrap the coefficient of disp in mtcars

```{r}
dispCoef <- function(data) {
  fit <- lm(mpg ~ cyl + disp + wt, data = data)
  coef(fit)[["disp"]]
}

set.seed(507)

ci2 <- makeBootstrapCI(dispCoef,
                       mtcars,
                       reps = 1000)
ci2
rebootstrap(ci2)
```

```{r}
mtcars_times <- compare_times(dispCoef, mtcars)

knitr::kable(
  mtcars_times,
  col.names = c("Method", "Median elapsed time (seconds)"),
  digits = 3
)
```

`r timing_comment(mtcars_times)` Each replicate fits a regression to 32 sampled rows. Parallel execution divides the 1,000 model fits between two workers, so its performance depends on how much fitting time it saves relative to the cost of starting the workers and returning the estimates.