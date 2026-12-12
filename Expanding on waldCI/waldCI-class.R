# Part 1. S4 class for closed, two-sided Wald intervals.
library(methods)

finiteScalar <- function(x) {
  is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
}

checkLevel <- function(level) {
  if (!finiteScalar(level) || level <= 0 || level >= 1)
    return("level must be a finite number strictly between 0 and 1")
  TRUE
}

criticalValue <- function(level) {
  # Near zero, the linear term of the normal quantile has machine precision.
  if (level < 1e-8) return(sqrt(pi / 2) * level)
  qnorm((1 - level) / 2, lower.tail = FALSE)
}

halfWidth <- function(lo, hi) {
  width <- hi - lo
  if (is.finite(width)) width / 2 else hi / 2 - lo / 2
}

setClass("waldCI",
  slots = c(lb = "numeric", ub = "numeric", level = "numeric"),
  prototype = list(lb = 0, ub = 0, level = 0.95),
  validity = function(object) {
    status <- checkLevel(object@level)
    if (!isTRUE(status)) return(status)
    if (!finiteScalar(object@lb) || !finiteScalar(object@ub))
      return("lb and ub must each be one finite number")
    if (object@lb > object@ub) return("lb must be less than or equal to ub")
    if (!is.finite(halfWidth(object@lb, object@ub) / criticalValue(object@level)))
      return("the implied standard error must be finite")
    TRUE
  }
)

makeWaldCI <- function(level, mean = NULL, sterr = NULL, lb = NULL, ub = NULL) {
  status <- checkLevel(level)
  if (!isTRUE(status)) stop(status, call. = FALSE)

  if (!is.null(mean) && !is.null(sterr) && is.null(lb) && is.null(ub)) {
    if (!finiteScalar(mean)) stop("mean must be one finite number")
    if (!finiteScalar(sterr) || sterr < 0)
      stop("sterr must be one finite, nonnegative number")
    margin <- criticalValue(level) * sterr
    lb <- mean - margin
    ub <- mean + margin
  } else if (!(is.null(mean) && is.null(sterr) && !is.null(lb) && !is.null(ub))) {
    stop("supply either mean and sterr together, or lb and ub together")
  }
  # new() runs the class validity method before returning the object.
  new("waldCI", lb = lb, ub = ub, level = level)
}

setGeneric("lb", function(x) standardGeneric("lb"))
setGeneric("ub", function(x) standardGeneric("ub"))
setGeneric("sterr", function(x) standardGeneric("sterr"))
setGeneric("level", function(x) standardGeneric("level"))
setGeneric("mean")

setMethod("lb", "waldCI", function(x) x@lb)
setMethod("ub", "waldCI", function(x) x@ub)
setMethod("level", "waldCI", function(x) x@level)
setMethod("mean", "waldCI", function(x, ...) {
  lb(x) + halfWidth(lb(x), ub(x))
})
setMethod("sterr", "waldCI", function(x) {
  halfWidth(lb(x), ub(x)) / criticalValue(level(x))
})

setMethod("show", "waldCI", function(object) {
  cat(sprintf("%g%% Wald CI [%g, %g] (mean = %g, SE = %g)\n",
              100 * level(object), lb(object), ub(object),
              mean(object), sterr(object)))
})

# Every setter rebuilds the interval through the validated constructor.
setGeneric("lb<-", function(x, value) standardGeneric("lb<-"))
setGeneric("ub<-", function(x, value) standardGeneric("ub<-"))
setGeneric("mean<-", function(x, value) standardGeneric("mean<-"))
setGeneric("sterr<-", function(x, value) standardGeneric("sterr<-"))
setGeneric("level<-", function(x, value) standardGeneric("level<-"))

setReplaceMethod("lb", "waldCI", function(x, value) {
  makeWaldCI(level(x), lb = value, ub = ub(x))
})
setReplaceMethod("ub", "waldCI", function(x, value) {
  makeWaldCI(level(x), lb = lb(x), ub = value)
})
setReplaceMethod("mean", "waldCI", function(x, value) {
  makeWaldCI(level(x), mean = value, sterr = sterr(x))
})
setReplaceMethod("sterr", "waldCI", function(x, value) {
  makeWaldCI(level(x), mean = mean(x), sterr = value)
})
setReplaceMethod("level", "waldCI", function(x, value) {
  makeWaldCI(value, mean = mean(x), sterr = sterr(x))
})

setGeneric("contains", function(x, value) standardGeneric("contains"))
setMethod("contains", "waldCI", function(x, value) {
  if (!is.numeric(value) || length(value) != 1L || !is.null(dim(value)))
    stop("value must be one number")
  lb(x) <= value && value <= ub(x)
})

setGeneric("overlap", function(x, y) standardGeneric("overlap"))
setMethod("overlap", c("waldCI", "waldCI"), function(x, y) {
  lb(x) <= ub(y) && lb(y) <= ub(x)
})

setGeneric("as.numeric")
setMethod("as.numeric", "waldCI", function(x, ...) c(lb(x), ub(x)))

setGeneric("transformCI", function(x, f) standardGeneric("transformCI"))
setMethod("transformCI", c("waldCI", "function"), function(x, f) {
  warning("f must be monotonic on the entire interval; verify this assumption.",
          call. = FALSE)
  left <- f(lb(x))
  right <- f(ub(x))
  if (!finiteScalar(left) || !finiteScalar(right))
    stop("f must return one finite number at each endpoint")
  # min and max also handle decreasing functions.
  makeWaldCI(level(x), lb = min(left, right), ub = max(left, right))
})

# Part 2. Run in the given order. Explicit printing also works with source().
ci1 <- makeWaldCI(0.95, lb = 17.2, ub = 24.7)
ci2 <- makeWaldCI(0.99, mean = 13, sterr = 2.5)
ci3 <- makeWaldCI(0.75, lb = 27.43, ub = 39.22)
show(ci1)
show(ci2)
show(ci3)
print(as.numeric(ci1))
print(as.numeric(ci2))
print(as.numeric(ci3))
print(lb(ci2))
print(ub(ci2))
print(mean(ci1))
print(sterr(ci3))
print(level(ci2))
lb(ci2) <- 10.5
mean(ci3) <- 34
level(ci3) <- .8
print(contains(ci1, 17))
print(contains(ci3, 44))
print(overlap(ci1, ci2))
eci1 <- transformCI(ci1, sqrt)
show(eci1)
print(mean(transformCI(ci2, log)))

# Part 3. Print each expected error and fail if an invalid operation succeeds.
expectError <- function(expr) {
  label <- paste(deparse(substitute(expr)), collapse = " ")
  message <- tryCatch({ force(expr); NULL }, error = conditionMessage)
  if (is.null(message)) stop("Expected an error for ", label)
  cat(label, " -> ", message, "\n", sep = "")
}

expectError(makeWaldCI(.95, mean = 0, sterr = -1))
expectError(makeWaldCI(.95, lb = 3, ub = 2))
expectError(makeWaldCI(.95, lb = -Inf, ub = 2))
expectError(makeWaldCI(.95, lb = 1, ub = Inf))

original <- ci1
expectError(lb(ci1) <- 30)
expectError(ub(ci1) <- 10)
expectError(mean(ci1) <- NA_real_)
expectError(sterr(ci1) <- -1)
expectError(level(ci1) <- 1)
stopifnot(identical(ci1, original), validObject(ci1))
