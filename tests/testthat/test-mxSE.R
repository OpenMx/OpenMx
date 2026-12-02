# ================================================================
# = check mxSE and other functions work with a 1-parameter model =
# ================================================================

# Created: 2019-03-24 04:57PM
# path = "~/bin/OpenMx/inst/models/passing/check_mxSE_works.R"

library(testthat)
context("check1_var_RAM_works")
library(OpenMx)

# ============================================
# = Make a super-simple 1 variance RAM model =
# ============================================
mData = matrix (1)
dimnames(mData) = list(c("X"), c("X"))

m1 = mxModel("one_is_the_loneliest_number", type="RAM",
	manifestVars = "X",
	mxPath(from="X", to = "X", arrows=2, lbound=0, labels= "X"),
	mxData(mData, type="cov", numObs = 10)
)
m1 = mxRun(m1)

# SE by expression with no warnings or errors
omxCheckCloseEnough(mxSE(X, m1), 0.4024916, .01)
omxCheckWarning(mxSE(X, m1), message=NA)

# SE by label with no warnings or errors
omxCheckCloseEnough(mxSE(X, m1), mxSE("X", m1), 1e-4)
foo <- "X"
omxCheckCloseEnough(mxSE(X, m1), mxSE(foo, m1, forceName=T), 1e-4)
omxCheckWarning(mxSE("X", m1), message=NA)

# Confint with 1 or more parameters in the model
expect_message(omxCheckCloseEnough(confint(m1), c(.111,1.688), 1e-3),
               "Wald type confidence")

test_that("mxSE handles user-supplied unnamed and reordered cov matrices", {
	data(demoOneFactor)
	manifests <- names(demoOneFactor)
	m2 <- mxModel("OneFactorSE", type="RAM",
		manifestVars = manifests, latentVars = "G",
		mxPath(from="G", to=manifests, labels=paste0("lambda", 1:5)),
		mxPath(from=manifests, arrows=2, labels=paste0("e", 1:5)),
		mxPath(from="G", arrows=2, free=FALSE, values=1),
		mxData(cov(demoOneFactor), type="cov", numObs=500)
	)
	m2 <- mxRun(m2, silent=TRUE)
	V <- vcov(m2)
	se_ref <- mxSE(lambda1^2, m2, silent=TRUE)

	# Unnamed cov with matching dimensions works (multi-param and 1-param)
	omxCheckCloseEnough(mxSE(lambda1^2, m2, cov=unname(V), silent=TRUE), se_ref, 1e-10)
	omxCheckCloseEnough(mxSE(X, m1, cov=unname(vcov(m1)), silent=TRUE), mxSE(X, m1, silent=TRUE), 1e-10)

	# Unnamed cov with wrong dimensions reports dimension mismatch
	expect_error(
		mxSE(lambda1^2, m2, cov=unname(V)[1:2, 1:2], silent=TRUE),
		"do not match the number of free parameters"
	)

	# Named cov in a different parameter order matches vcov(m2)
	perm <- rev(rownames(V))
	V_perm <- V[perm, perm]
	omxCheckCloseEnough(mxSE(lambda1^2, m2, cov=V_perm, silent=TRUE), se_ref, 1e-10)
	omxCheckCloseEnough(mxSE(lambda1^2, m2, cov=V_perm, details=TRUE, silent=TRUE)$Cov,
	                    mxSE(lambda1^2, m2, details=TRUE, silent=TRUE)$Cov, 1e-10)
})
