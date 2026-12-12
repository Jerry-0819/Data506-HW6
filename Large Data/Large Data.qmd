# Problem 3 - Large data

```{r}
#| label: large-data-setup
#| output: false

library(lme4)
library(ggplot2)

# Run the script to create data
source("https://phuongov.github.io/stats506-f26/Homework%206/ps06q3.R")

# Keep only the columns used by the six models
predictors <- c("prior_gpa", "forum_posts", "quiz_attempts")
df <- df[c("country", "completed_course", predictors, "device_type")]
```

## a) Fit one model per country

```{r}
# Both parts call this function so they fit exactly the same model.
fit_country <- function(rows) {
  dat <- df[rows, , drop = FALSE]

  # Each predictor uses the mean and SD of the current country.
  for (variable in predictors) {
    dat[[variable]] <- as.numeric(scale(dat[[variable]]))
  }

  fit <- glmer(
    completed_course ~ prior_gpa + forum_posts + quiz_attempts +
      (1 | device_type),
    data = dat,
    family = binomial(link = "logit")
  )

  # Keep all four fixed effects and the device random-intercept SD.
  # Returning these estimates avoids storing six large fitted objects.
  c(fixef(fit),
    device_sd = unname(attr(VarCorr(fit)$device_type, "stddev")))
}

serial_time <- system.time({
  country_rows <- split(seq_len(nrow(df)), df$country)

  serial_results <- lapply(country_rows, function(rows) {
    model_time <- system.time({
      estimates <- fit_country(rows)
    })

    list(estimates = estimates, seconds = model_time[["elapsed"]])
  })
})

timing_table <- data.frame(
  country = names(country_rows),
  observations = lengths(country_rows),
  elapsed_seconds = vapply(serial_results, function(x) x$seconds, numeric(1)),
  row.names = NULL
)

knitr::kable(
  timing_table,
  col.names = c("Country", "Observations", "Elapsed seconds"),
  digits = 2,
  caption = "Time to standardize predictors, fit the model, and extract estimates."
)
```

```{r}
#| label: fig-forum-posts
#| fig-cap: "Estimated change in completion log-odds for one within-country standard deviation more forum posts."

serial_estimates <- do.call(rbind, lapply(serial_results, `[[`, "estimates"))

plot_data <- data.frame(
  country = rownames(serial_estimates),
  estimate = serial_estimates[, "forum_posts"]
)

ggplot(plot_data, aes(x = estimate, y = reorder(country, estimate))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(size = 3, color = "steelblue4") +
  labs(
    x = "Forum-post coefficient (log-odds per within-country SD)",
    y = "Country"
  ) +
  theme_minimal()
```

A positive coefficient means that more forum posts are associated with higher
completion odds within that country, holding prior GPA, quiz attempts, and
device type fixed. Because each country has its own standard deviation, a
one-SD increase can represent a different number of posts in each country.

## b) Minimize the running time

The six country models can run independently. I use two forked workers on
macOS or Linux and start the largest country first. When a worker finishes,
it can take the next available country. This helps balance the workload
because the six countries have different sample sizes.

```{r}
parallel_time <- system.time({
  # Include row grouping, scheduling, fitting, and coefficient extraction.
  country_rows <- split(seq_len(nrow(df)), df$country)
  largest_first <- order(lengths(country_rows), decreasing = TRUE)
  jobs <- country_rows[largest_first]

  parallel_results <- parallel::mclapply(
    jobs,
    fit_country,
    mc.cores = 2L,
    mc.preschedule = FALSE
  )

  # Restore the country order used in part 1 before comparing estimates.
  parallel_estimates <- do.call(rbind, parallel_results)
  parallel_estimates <- parallel_estimates[names(country_rows), , drop = FALSE]
})

serial_seconds <- serial_time[["elapsed"]]
parallel_seconds <- parallel_time[["elapsed"]]
speedup <- serial_seconds / parallel_seconds

knitr::kable(
  data.frame(
    Method = c("Serial", "Parallel (2 workers)"),
    Elapsed_seconds = c(serial_seconds, parallel_seconds)
  ),
  col.names = c("Method", "Total elapsed seconds"),
  digits = 2
)
```

The ratio of serial to parallel elapsed time was `r round(speedup, 2)`.
A ratio above 1 means parallel execution finished sooner. Both timings
start with the same data and exclude data generation and plotting.

```{r}
# Compare every fixed effect and the device random intercept SD by country.
match_check <- all.equal(serial_estimates, parallel_estimates, tolerance = 1e-8)
print(match_check)

difference_table <- data.frame(
  country = rownames(serial_estimates),
  max_absolute_difference =
    apply(abs(serial_estimates - parallel_estimates), 1, max),
  row.names = NULL
)

knitr::kable(
  difference_table,
  col.names = c("Country", "Largest absolute difference")
)

stopifnot(isTRUE(match_check))
```