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
# omxEvalFit: evaluate the fit function once without optimizing.
#

library(OpenMx)
library(testthat)
context("EvalFit")

test_that("omxEvalFit leaves parameters untouched", {
	set.seed(7)
	df = data.frame(x = rnorm(60), y = rnorm(60))
	m0 = mxModel("t", type = "RAM", manifestVars = c("x", "y"),
		mxPath("one", to = c("x", "y")), mxPath("x", to = "y", values = 0.1),
		mxPath("x", arrows = 2, values = 1), mxPath("y", arrows = 2, values = 1),
		mxData(df, type = "raw"))
	before = omxGetParameters(m0)
	m1 = omxEvalFit(m0)
	expect_equal(omxGetParameters(m1), before)
	expect_true(is.finite(m1$output$Minus2LogLikelihood))
})

test_that("omxEvalFit value matches fitted -2LL", {
	set.seed(7)
	df = data.frame(x = rnorm(60), y = rnorm(60))
	df$y = df$y + 0.6 * df$x
	m0 = mxModel("t", type = "RAM", manifestVars = c("x", "y"),
		mxPath("one", to = c("x", "y")), mxPath("x", to = "y"),
		mxPath("x", arrows = 2, values = 1), mxPath("y", arrows = 2, values = 1),
		mxData(df, type = "raw"))
	fit = mxRun(m0, silent = TRUE)
	expect_equal(omxEvalFit(fit, return = "value"), fit$output$Minus2LogLikelihood, tolerance = 1e-6)
})

test_that("omxEvalFit applies options and validates names", {
	set.seed(7)
	df = data.frame(x = rnorm(60), y = rnorm(60))
	m0 = mxModel("t", type = "RAM", manifestVars = c("x", "y"),
		mxPath("one", to = c("x", "y")), mxPath("x", to = "y"),
		mxPath("x", arrows = 2, values = 1), mxPath("y", arrows = 2, values = 1),
		mxData(df, type = "raw"))
	m1 = omxEvalFit(m0, options = list(mvnRelEps = 1e-3))
	expect_equal(mxOption(m1, "mvnRelEps"), 1e-3)
	expect_error(omxEvalFit(m0, options = list(bogusOption = 1)), "Unknown option")
	expect_error(omxEvalFit(m0, options = "warn"), "named list")
})

test_that("omxEvalFit works for WLS fit functions", {
	set.seed(11)
	df = data.frame(x = rnorm(80), y = rnorm(80))
	m0 = mxModel("w", type = "RAM", manifestVars = c("x", "y"),
		mxPath("one", to = c("x", "y")), mxPath("x", to = "y"),
		mxPath("x", arrows = 2, values = 1), mxPath("y", arrows = 2, values = 1),
		mxData(df, type = "raw"), mxFitFunctionWLS(allContinuousMethod = "marginals"))
	v = omxEvalFit(m0, return = "value")
	expect_true(is.numeric(v) && length(v) == 1 && is.finite(v))
})
