# Perform one step of iterative proportional updating

C++ routines to invoke a single iteration of the Iterative proportional
updating (IPU) scheme. Targets and classes are assumed to be one
dimensional in the `ipf_step` functions. `combine_factors` aggregates
several vectors of type factor into a single one to allow
multidimensional ipu-steps. See examples.

## Usage

``` r
ipf_step_ref(w, classes, targets)

ipf_step(w, classes, targets)

ipf_step_f(w, classes, targets)

combine_factors(dat, targets)
```

## Arguments

- w:

  a numeric vector of weights. All entries should be positive.

- classes:

  a factor variable. Must have the same length as `w`.

- targets:

  key figure to target with the ipu scheme. A numeric verctor of the
  same length as `levels(classes)`. This can also be a `table` produced
  by `xtabs`. See examples.

- dat:

  a `data.frame` containing the factor variables to be combined.

## Details

`ipf_step` returns the adjusted weights. `ipf_step_ref` does the same,
but updates `w` by reference rather than returning. `ipf_step_f` returns
a multiplicator: adjusted weights divided by unadjusted weights.
`combine_factors` is designed to make `ipf_step` work with contingency
tables produced by [xtabs](https://rdrr.io/r/stats/xtabs.html).

## Examples

``` r

############# one-dimensional ipu ##############

## create random data
nobs <- 10
classLabels <- letters[1:3]
dat = data.frame(
  weight = exp(rnorm(nobs)),
  household = factor(sample(classLabels, nobs, replace = TRUE))
)
dat
#>       weight household
#> 1  0.8210882         a
#> 2  0.2536473         a
#> 3  1.2265763         b
#> 4  3.5370689         c
#> 5  0.1752506         a
#> 6  0.3868409         c
#> 7  0.4395651         a
#> 8  4.4332161         c
#> 9  0.9413207         a
#> 10 0.2706252         c

## create targets (same lenght as classLabels!)
targets <- 3:5

## calculate weights
new_weight <- ipf_step(dat$weight, dat$household, targets)
cbind(dat, new_weight)
#>       weight household new_weight
#> 1  0.8210882         a  0.9362921
#> 2  0.2536473         a  0.2892356
#> 3  1.2265763         b  4.0000000
#> 4  3.5370689         c  2.0498209
#> 5  0.1752506         a  0.1998393
#> 6  0.3868409         c  0.2241841
#> 7  0.4395651         a  0.5012389
#> 8  4.4332161         c  2.5691609
#> 9  0.9413207         a  1.0733940
#> 10 0.2706252         c  0.1568341

## check solution
xtabs(new_weight ~ dat$household)
#> dat$household
#> a b c 
#> 3 4 5 

## calculate weights "by reference"
ipf_step_ref(dat$weight, dat$household, targets)
dat
#>       weight household
#> 1  0.9362921         a
#> 2  0.2892356         a
#> 3  4.0000000         b
#> 4  2.0498209         c
#> 5  0.1998393         a
#> 6  0.2241841         c
#> 7  0.5012389         a
#> 8  2.5691609         c
#> 9  1.0733940         a
#> 10 0.1568341         c

############# multidimensional ipu ##############

## load data
factors <- c("time", "sex", "smoker", "day")
tips <- data.frame(sex=c("Female","Male","Male"), day=c("Sun","Mon","Tue"),
time=c("Dinner","Lunch","Lunch"), smoker=c("No","Yes","No"))
tips <- tips[factors]

## combine factors
con <- xtabs(~., tips)
cf <- combine_factors(tips, con)
cbind(tips, cf)[sample(nrow(tips), 10, replace = TRUE),]
#>       time    sex smoker day cf
#> 2    Lunch   Male    Yes Mon  8
#> 2.1  Lunch   Male    Yes Mon  8
#> 3    Lunch   Male     No Tue 20
#> 3.1  Lunch   Male     No Tue 20
#> 1   Dinner Female     No Sun  9
#> 1.1 Dinner Female     No Sun  9
#> 1.2 Dinner Female     No Sun  9
#> 1.3 Dinner Female     No Sun  9
#> 1.4 Dinner Female     No Sun  9
#> 1.5 Dinner Female     No Sun  9

## adjust weights
weight <- rnorm(nrow(tips)) + 5
adjusted_weight <- ipf_step(weight, cf, con)

## check outputs
con2 <- xtabs(adjusted_weight ~ ., data = tips)
sum((con - con2)^2)
#> [1] 0
```
