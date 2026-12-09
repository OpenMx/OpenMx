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
# mxPathOverwrite option: warn/error/allow on RAM counterpart overwrites,
# both arrow directions. Every case pins the option explicitly (save/restore),
# so these tests are independent of the default. Silence is asserted with
# omxCheckWarning (available everywhere); messages with expect_* (regexp).
#

library(OpenMx)
library(testthat)
context("PathOverwriteOption")

buildOverwrite <- function(dir) {
	p1 = mxPath(from = "x1", to = "x2", arrows = 1, labels = "b_x2_x1")
	p2 = mxPath(from = "x1", to = "x2", arrows = 2, labels = "v_x2_x1")
	if (dir == "oneThenTwo") {
		mxModel(type = "RAM", manifestVars = c("x1", "x2"), p1, p2)
	} else {
		mxModel(type = "RAM", manifestVars = c("x1", "x2"), p2, p1)
	}
}

test_that("mxPathOverwrite warn clears counterpart both directions", {
	old = getOption("mxPathOverwrite")
	on.exit(options(mxPathOverwrite = old), add = TRUE)
	options(mxPathOverwrite = "warn")
	expect_warning(m1 <- buildOverwrite("oneThenTwo"), "overwritten")
	expect_equal(names(coef(m1)), "v_x2_x1")
	expect_warning(m2 <- buildOverwrite("twoThenOne"), "overwritten")
	expect_equal(names(coef(m2)), "b_x2_x1")
})

test_that("mxPathOverwrite error stops both directions", {
	old = getOption("mxPathOverwrite")
	on.exit(options(mxPathOverwrite = old), add = TRUE)
	options(mxPathOverwrite = "error")
	expect_error(buildOverwrite("oneThenTwo"), "overwritten")
	expect_error(buildOverwrite("twoThenOne"), "overwritten")
})

test_that("mxPathOverwrite allow keeps both paths silently", {
	old = getOption("mxPathOverwrite")
	on.exit(options(mxPathOverwrite = old), add = TRUE)
	options(mxPathOverwrite = "allow")
	omxCheckWarning(m1 <- buildOverwrite("oneThenTwo"), NA)
	expect_equal(sort(names(coef(m1))), c("b_x2_x1", "v_x2_x1"))
	omxCheckWarning(m2 <- buildOverwrite("twoThenOne"), NA)
	expect_equal(sort(names(coef(m2))), c("b_x2_x1", "v_x2_x1"))
})

test_that("mxPathOverwrite unknown values error", {
	old = getOption("mxPathOverwrite")
	on.exit(options(mxPathOverwrite = old), add = TRUE)
	options(mxPathOverwrite = "bogus")
	expect_error(buildOverwrite("oneThenTwo"), "mxPathOverwrite")
})
