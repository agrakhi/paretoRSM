# paretoRSM

Three-level designs for screening and response surface estimation in one experiment, when the active terms of the second-order model are selected by the lasso.

The package accompanies the paper "Pareto-Efficient Designs for Screening and Response Surface Estimation" by [Shayan Sareen](https://github.com/stylishkabutar), [Tanmoy Ghosh](https://github.com/tanmoyghosh704-lang), [Rakhi Singh](https://github.com/agrakhi) and [Rahul Ghosh](https://github.com/mail2rahulghosh007-coder). With it you can

- use a stored design for 4 to 8 factors,
- create a new design for another number of factors or runs,
- compute the two criteria for your own three-level design,
- select the active terms after the experiment.

## Installation

```r
install.packages("remotes")
remotes::install_github("USERNAME/paretoRSM")
```

The package contains C++ code. On Windows, install [Rtools](https://cran.r-project.org/bin/windows/Rtools/) first.

## Use a stored design

```r
library(paretoRSM)
catalogue_sizes()              # available numbers of factors p and runs n
d <- catalogue_design(6, 13)   # 6 factors, 13 runs
hec_hsc(d)
```

The levels are -1, 0 and 1. Each row is a run and each column is a factor. Run the rows in random order.

## Create a new design

If your size is not stored, construct a design in three steps. The example has 4 factors and 11 runs. The number of runs must be at least p + 2.

**Step 1. Search for designs.** `pareto_front()` returns the designs that it finds for which no other design is better on both criteria.

```r
front <- pareto_front(p = 4, n = 11, verbose = TRUE)
front                          # HEC and HSC of each design
```

**Step 2. Choose one design.** `choose_design()` compares the designs on the front by a screening simulation and returns the one with the highest mean score.

```r
best <- choose_design(front)
best$values                    # HEC and HSC of the chosen design
best$design                    # the design
```

**Step 3. Save the design.**

```r
write.csv(best$design, "my_design.csv", row.names = FALSE)
```

### Options for the search

A search from more starting designs can find better designs, but it takes longer.

| Argument | Meaning | Default |
|---|---|---|
| `random_starts` | number of random starting designs | 1 |
| `start_designs` | list of your own starting designs, with levels -1, 0 and 1 | none |
| `method` | `"coordinate"`, `"row"` or `"both"` exchanges | `"both"` |
| `max_minutes` | time limit in minutes for each row exchange | no limit |
| `seed` | seed for the random starting designs | 1 |
| `verbose` | print progress | `FALSE` |

### Computing time

The example with 4 factors and 11 runs takes less than a minute. The time grows quickly with the numbers of factors and runs. From one starting design, each exchange method took up to 20 minutes for 5 factors in 21 runs, and between 6 and 11 hours for 8 factors in 45 runs. For a quick first result, use `method = "coordinate"`, which skips the row exchange. The argument `max_minutes` limits the row exchange only.

## Compute the criteria for your own design

```r
hec_hsc(my_design)             # a matrix with levels -1, 0 and 1
```

HEC (heredity estimation criterion) measures how well conditioned the candidate models are. HSC (heredity selection criterion) measures how well the inactive terms are separated from each candidate model. Each candidate model contains all main effects and a few second-order terms, so it obeys strong heredity. Smaller values are better. Both criteria are zero for an orthogonal array of strength four. Compare only designs with the same numbers of factors and runs, because the candidate models depend on both.

## Analyze the experiment

`lasso_select()` takes the design and the responses in the same run order. Here the responses are simulated.

```r
d <- catalogue_design(6, 13)
set.seed(1)
y <- 5 * d[, 1] + 4 * d[, 2] + 4 * d[, 1] * d[, 2] + rnorm(13)
fit <- lasso_select(d, y)
fit$terms                      # selected terms: x1, x2, x1:x2
coef(fit$fit)                  # least squares estimates
```

## Help

```r
help(package = "paretoRSM")
```

## License

GPL (version 3 or later).
