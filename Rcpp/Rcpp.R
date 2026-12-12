---
title: "Problem 1: Rcpp - Sample Skewness"
format: html
engine: knitr
---

## a) Calculate sample skewness using Rcpp

```{r}
Rcpp::cppFunction('
double C_skewness(Rcpp::NumericVector x) {
    R_xlen_t n = x.size();

    // First pass: calculate the sample mean
    double total = 0.0;
    for (R_xlen_t i = 0; i < n; ++i) {
        total += x[i];
    }
    double x_bar = total / n;

    // Second pass: sum up squared and cubed deviations.
    double sum2 = 0.0;
    double sum3 = 0.0;
    for (R_xlen_t i = 0; i < n; ++i) {
        double d = x[i] - x_bar;
        double d2 = d * d;
        sum2 += d2;
        sum3 += d2 * d;
    }

    double m2 = sum2 / n;
    double m3 = sum3 / n;
    return m3 / std::pow(m2, 1.5);
}
')
```

## b) Calculate sample skewness by using R

```{r}
R_skewness <- function(x) {
  d <- x - mean(x)
  m2 <- mean(d^2)
  m3 <- mean(d^3)
  m3 / m2^(3/2)
}
```

## c) Compare the results

```{r}
set.seed(506)
x <- rnorm(1000)

cpp_result <- C_skewness(x)
r_result <- R_skewness(x)

c(Rcpp = cpp_result, base_R = r_result)
all.equal(cpp_result, r_result)
```

## d) Benchmark the two functions

For each vector, both functions use the same observation. The table reports the median runtime over 50 calls to each function. The speedup is the median R time divided by the median Rcpp time.

```{r}
benchmark_size <- function(n) {
  x <- rnorm(n)

  timings <- microbenchmark::microbenchmark(
    Rcpp = C_skewness(x),
    base_R = R_skewness(x),
    times = 50L
  )

  # Convert nanoseconds to milliseconds.
  cpp_ms <- median(timings$time[timings$expr == "Rcpp"]) / 1e6
  r_ms <- median(timings$time[timings$expr == "base_R"]) / 1e6

  data.frame(n = n, cpp_ms = cpp_ms, r_ms = r_ms, speedup = r_ms / cpp_ms)
}

set.seed(506)
sizes <- c(1000L, 100000L, 1000000L)
results <- do.call(rbind, lapply(sizes, benchmark_size))

knitr::kable(
  results,
  col.names = c("Vector length", "Rcpp (ms)", "Base R (ms)", "Speedup"),
  digits = c(0, 5, 5, 2),
  format.args = list(big.mark = ",", scientific = FALSE)
)
```

## e) Discuss computational performance

Rcpp was faster at `r sum(results$speedup > 1)` of the three vector lengths. As the length increased from 1,000 to 100,000 to 1,000,000, the measured speedups were `r paste(sprintf("%.2f times", results$speedup), collapse = ", ")`, respectively.

Both functions take time proportional to the vector length. The C++ loop accumulates both moments together, while the base R function creates intermediate vectors for the centered values and their powers. Avoiding those allocations can reduce runtime as the vector grows.