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


#------------------------------------------------------------------------------
# predict() for RAM models, no-newdata path (work unit 3)
#
# Fixed parameters make every expectation a closed form of known constants:
# loadings .7/.8, residuals .51/.36, var(G) = 1, means 0, so the implied
# manifest covariance is [[1, .56], [.56, 1]] whatever the data say.

library(OpenMx)
library(testthat)
context("PredictRAM")
suppressWarnings(RNGversion("3.5"))

skip_on_cran()

fixedModel <- mxModel("predFixed", type="RAM",
	manifestVars=c("x1", "x2"), latentVars="G",
	mxPath(from="G", to=c("x1", "x2"), free=FALSE, values=c(.7, .8)),
	mxPath(from=c("x1", "x2"), arrows=2, free=FALSE, values=c(.51, .36)),
	mxPath(from="G", arrows=2, free=FALSE, values=1),
	mxPath(from="one", to=c("x1", "x2", "G"), free=FALSE, values=0),
	mxData(data.frame(x1=c(1, NA, NA), x2=c(-0.5, 2, NA)), type="raw"))
fixedRun <- mxRun(fixedModel, silent=TRUE)

#--- type='observed': each manifest conditioned on the other ------------------
pObs <- predict(fixedRun, type='observed')
omxCheckEquals(dim(pObs), c(3, 2, 3))
omxCheckEquals(dimnames(pObs)[[2]], c("x1", "x2"))
omxCheckEquals(dimnames(pObs)[[3]], c("est", "lower", "upper"))

# Row 1 complete: E[x1 | x2 = -.5] = .56 * -.5, se = sqrt(1 - .56^2)
omxCheckCloseEnough(pObs[1, "x1", "est"], -0.28)
omxCheckCloseEnough(pObs[1, "x1", "lower"], -0.28 - qnorm(.975) * sqrt(1 - 0.56^2))
omxCheckCloseEnough(pObs[1, "x1", "upper"], -0.28 + qnorm(.975) * sqrt(1 - 0.56^2))
omxCheckCloseEnough(pObs[1, "x2", "est"], 0.56)

# Row 2 has x1 missing: E[x1 | x2 = 2] = 1.12, while the unconditioned
# x2 falls back to its marginal mean of 0 with se 1
omxCheckCloseEnough(pObs[2, "x1", "est"], 1.12)
omxCheckCloseEnough(pObs[2, "x2", "est"], 0)
omxCheckCloseEnough(pObs[2, "x2", "upper"] - pObs[2, "x2", "est"], qnorm(.975))

# Row 3 is fully missing: marginal means via the C backend agree
omxCheckCloseEnough(pObs[3, , "est"],
	as.numeric(mxGetExpected(fixedRun, "means")))
omxCheckCloseEnough(pObs[3, , "upper"] - pObs[3, , "est"],
	c(x1=qnorm(.975), x2=qnorm(.975)))

#--- type='latent': E[G | row] -------------------------------------------------
pLat <- predict(fixedRun, type='latent')
omxCheckEquals(dim(pLat), c(3, 1, 3))
omxCheckEquals(dimnames(pLat)[[2]], "G")

# Row 1: same conditioning as the work-unit-2 hand calculation
omxCheckCloseEnough(pLat[1, "G", "est"], 0.06993, 1e-4)
omxCheckCloseEnough(pLat[1, "G", "upper"] - pLat[1, "G", "est"],
	qnorm(.975) * 0.51719, 1e-4)
# Row 2: E[G | x2 = 2] = .8 * 2, se = sqrt(1 - .64)
omxCheckCloseEnough(pLat[2, "G", "est"], 1.6)
omxCheckCloseEnough(pLat[2, "G", "est"] - pLat[2, "G", "lower"], qnorm(.975) * 0.6)
# Row 3: marginal latent moments
omxCheckCloseEnough(pLat[3, "G", "est"], 0)
omxCheckCloseEnough(pLat[3, "G", "upper"] - pLat[3, "G", "est"], qnorm(.975))

#--- method handling -----------------------------------------------------------
# Default (no method) predicts; anything but Regression stops
pDefault <- predict(fixedRun)
omxCheckEquals(dim(pDefault), c(3, 1, 3))
omxCheckError(predict(fixedRun, method='ML'), "only implemented for method='Regression'")

#--- newdata identical to the training rows reproduces them -------------------------
pSame <- predict(fixedRun, newdata=data.frame(x1=c(1, NA, NA), x2=c(-0.5, 2, NA)),
	type='observed')
omxCheckCloseEnough(pSame, pObs)

#--- not-yet paths fail loudly --------------------------------------------------

ordModel <- mxModel("predOrd", type="RAM",
	manifestVars=c("x1", "x2"), latentVars="G",
	mxPath(from="G", to=c("x1", "x2")),
	mxPath(from=c("x1", "x2"), arrows=2),
	mxPath(from="G", arrows=2, free=FALSE, values=1),
	mxPath(from="one", to=c("x1", "x2")),
	mxThreshold(c("x1", "x2"), nThresh=2),
	mxData(data.frame(x1=ordered(rep(1:3, 20)), x2=ordered(rep(3:1, 20))), type="raw"))
omxCheckError(predict(ordModel), "thresholds (ordinal data)")


#------------------------------------------------------------------------------
# Agreement with the independent Regression factor-score implementation
set.seed(8128)
n <- 200
simG <- rnorm(n)
simDat <- data.frame(x1=0.7 * simG + sqrt(0.51) * rnorm(n),
	x2=0.8 * simG + sqrt(0.36) * rnorm(n))
fitModel <- mxModel("predFit", type="RAM",
	manifestVars=c("x1", "x2"), latentVars="G",
	mxPath(from="G", to=c("x1", "x2")),
	mxPath(from=c("x1", "x2"), arrows=2),
	mxPath(from="G", arrows=2, free=FALSE, values=1),
	mxPath(from="one", to=c("x1", "x2")),
	mxData(simDat, type="raw"))
fitRun <- mxRun(fitModel, silent=TRUE)

pFit <- predict(fitRun, type='latent')
fsFit <- mxFactorScores(fitRun, 'Regression')
omxCheckCloseEnough(pFit[, "G", "est"], fsFit[, "G", 1])
omxCheckCloseEnough((pFit[, "G", "upper"] - pFit[, "G", "est"]) / qnorm(.975),
	fsFit[, "G", 2])
