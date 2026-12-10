#
#   Copyright 2026 by the individuals mentioned in the source code history
#
#   Licensed under the Apache License, Version 2.0 (the "License");
#   you may not use this file except in compliance with the License.
#   You may obtain a copy of the License at
#
#        http://www.apache.org/licenses/LICENSE-2.0
#
#   Unless required by applicable law or agreed to in writing, software
#   distributed under the License is distributed on an "AS IS" BASIS,
#   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
#   See the License for the specific language governing permissions and
#   limitations under the License.
#


#------------------------------------------------------------------------------
# Asking for standard errors when there is no data must skip cleanly with a
# clear message (not die in the constraint algebra, and never fake zero SEs).
#


library(OpenMx)
library(testthat)
context("seWithoutData")

test_that("constrained SEs without data skip with a clear message", {
	m = mxModel("noDataSE",
		mxMatrix(name = "link", nrow = 2, ncol = 1, free = TRUE, lbound = -1, values = .1),
		mxMatrix(name = "dog", nrow = 1, ncol = 1, free = TRUE, values = -1),
		mxFitFunctionAlgebra("dog"),
		mxConstraint(dog > link[1,1] + link[2,1]))
	warns = character()
	f = withCallingHandlers(mxRun(m, silent = TRUE),
		warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
	expect_true(any(grepl("no data", warns, fixed = TRUE)))
	expect_true(all(is.na(f$output$standardErrors)))
})

test_that("constrained SEs with data still compute", {
	covariance = matrix(c(1.0, 0.5, 0.5, 1.0), nrow = 2, dimnames = list(c("a", "b"), c("a", "b")))
	means = c(0, 0)
	names(means) = c("a", "b")
	m = mxModel("withDataSE",
		mxMatrix(name = "expectedCov", "Symm", 2, 2, free = TRUE, values = c(1, 0, 1), labels = c("var1", "cov12", "var2")),
		mxMatrix(name = "expectedMean", "Full", 1, 2, free = TRUE, labels = c("m1", "m2")),
		mxExpectationNormal("expectedCov", "expectedMean", dimnames = c("a", "b")),
		mxFitFunctionML(),
		mxData(covariance, "cov", means, numObs = 500),
		mxConstraint(var1 > 0.01))
	warns = character()
	f = withCallingHandlers(mxRun(m, silent = TRUE),
		warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
	expect_false(any(grepl("no data", warns, fixed = TRUE)))
	expect_true(all(is.finite(f$output$standardErrors)))
})
