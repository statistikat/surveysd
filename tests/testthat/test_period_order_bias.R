#################################
# calc.stError(): unsorted periods and bias with several variables;
# recalib(): ordered factors
#

library(surveysd)
library(data.table)

eusilc <- demo.eusilc(n = 3, prettyNames = TRUE)
eusilc[, onePerson := hsize == 1]
db <- draw.bootstrap(eusilc, REP = 5, hid = "hid", weights = "pWeight",
                     strata = "region", period = "year", seed = 1)

test_that("period.mean does not depend on the row order of the data", {
  db5 <- draw.bootstrap(demo.eusilc(n = 5, prettyNames = TRUE), REP = 5, hid = "hid",
                        weights = "pWeight", strata = "region", period = "year", seed = 1)
  a <- calc.stError(db5, var = "povertyRisk", fun = weightedRatio, period.mean = 3)$Estimates
  db2 <- db5[order(-year)]
  for (x in c("weights", "period", "b.rep")) setattr(db2, x, attr(db5, x))
  b <- calc.stError(db2, var = "povertyRisk", fun = weightedRatio, period.mean = 3)$Estimates
  setkey(a, year); setkey(b, year)
  expect_equal(b$val_povertyRisk, a$val_povertyRisk)
  yr <- a[!grepl("_", year), val_povertyRisk]
  expect_equal(a[grepl("_", year), val_povertyRisk],
               c(mean(yr[1:3]), mean(yr[2:4]), mean(yr[3:5])))
})

test_that("bias with several variables gives the same means as one at a time", {
  one <- calc.stError(db, var = "povertyRisk", fun = weightedRatio, bias = TRUE)$Estimates
  both <- calc.stError(db, var = c("povertyRisk", "onePerson"), fun = weightedRatio,
                       bias = TRUE)$Estimates
  expect_equal(both$mean_povertyRisk, one$mean_povertyRisk)
})

test_that("recalib accepts an ordered factor", {
  db[, ageo := factor(age, ordered = TRUE)]
  expect_error(recalib(db, conP.var = "ageo", conH.var = "region", verbose = FALSE), NA)
})
