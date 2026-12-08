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
# predict() with newdata on state space models must stop (newdata would
# otherwise be silently ignored); the no-newdata Kalman path is unaffected.
#

library(OpenMx)
library(testthat)
context("PredictStateSpace")

test_that("predict stops on newdata for state space models", {
	data(demoOneFactor)
	nvar = ncol(demoOneFactor)
	varnames = colnames(demoOneFactor)
	m1 = mxModel(model="ssNewdata",
		mxMatrix("Full", 1, 1, TRUE, .3, name="A"),
		mxMatrix("Zero", 1, 1, name="B"),
		mxMatrix("Full", nvar, 1, TRUE, .6, name="C", dimnames=list(varnames, "F1")),
		mxMatrix("Zero", nvar, 1, name="D"),
		mxMatrix("Diag", 1, 1, FALSE, 1, name="Q"),
		mxMatrix("Diag", nvar, nvar, TRUE, .2, name="R"),
		mxMatrix("Zero", 1, 1, name="x0"),
		mxMatrix("Diag", 1, 1, FALSE, 1, name="P0"),
		mxMatrix("Zero", 1, 1, name="u"),
		mxData(observed=demoOneFactor[1:20,], type="raw"),
		mxExpectationStateSpace("A", "B", "C", "D", "Q", "R", "x0", "P0", "u"),
		mxFitFunctionML()
	)
	r = mxRun(m1, silent=TRUE)
	expect_error(predict(r, newdata=demoOneFactor[1:5,], method="Kalman"), "newdata")
	p = predict(r, method="Kalman")
	expect_true(is.array(p))
	expect_equal(dim(p)[3], 3)
})
