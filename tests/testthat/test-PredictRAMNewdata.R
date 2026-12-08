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
# predict() for RAM models with newdata (work unit 4)
#
# The loading of x1 on G is the definition variable d. With d = 2 the
# implied moments are closed forms of known constants: loadings (1.4, .8),
# residuals .51/.36, var(G) = 1, means 0, so
# Sigma = [[4.51, 1.6], [1.6, 1.0]].

library(OpenMx)
library(testthat)
context("PredictRAMNewdata")
suppressWarnings(RNGversion("3.5"))

skip_on_cran()

trainDat <- data.frame(x1=c(1.4, NA), x2=c(1, 1), d=c(1, 1))
defModel <- mxModel("predDef", type="RAM",
	manifestVars=c("x1", "x2"), latentVars="G",
	mxPath(from="G", to="x1", labels="data.d", free=FALSE, values=1),
	mxPath(from="G", to="x2", free=FALSE, values=0.8),
	mxPath(from=c("x1", "x2"), arrows=2, free=FALSE, values=c(.51, .36)),
	mxPath(from="G", arrows=2, free=FALSE, values=1),
	mxPath(from="one", to=c("x1", "x2", "G"), free=FALSE, values=0),
	mxData(trainDat, type="raw"))
defRun <- mxRun(defModel, silent=TRUE)

newDat <- data.frame(x1=c(NA, 3.2), x2=c(1, 1), d=c(2, 2))

#--- type='observed' ------------------------------------------------------------
pNew <- predict(defRun, newdata=newDat, type='observed')
omxCheckEquals(dim(pNew), c(2, 2, 3))

# Row 1: E[x1 | x2 = 1, d = 2] = 1.6, se = sqrt(4.51 - 1.6^2)
omxCheckCloseEnough(pNew[1, "x1", "est"], 1.6)
omxCheckCloseEnough(pNew[1, "x1", "upper"] - pNew[1, "x1", "est"],
	qnorm(.975) * sqrt(4.51 - 1.6^2))
# Row 2: E[x2 | x1 = 3.2, d = 2] = 1.6/4.51 * 3.2
omxCheckCloseEnough(pNew[2, "x2", "est"], 1.6 / 4.51 * 3.2, 1e-6)
omxCheckCloseEnough(pNew[2, "x2", "upper"] - pNew[2, "x2", "est"],
	qnorm(.975) * sqrt(1 - 1.6^2 / 4.51), 1e-6)

#--- type='latent' ----------------------------------------------------------------
pNewLat <- predict(defRun, newdata=newDat, type='latent')
# Row 1: E[G | x2 = 1] = .8, se = sqrt(1 - .64)
omxCheckCloseEnough(pNewLat[1, "G", "est"], 0.8)
omxCheckCloseEnough(pNewLat[1, "G", "est"] - pNewLat[1, "G", "lower"],
	qnorm(.975) * 0.6)
# Row 2: E[G | x1 = 3.2, x2 = 1, d = 2] ~= 1.39077, se ~= .30685
omxCheckCloseEnough(pNewLat[2, "G", "est"], 1.39077, 1e-3)
omxCheckCloseEnough(pNewLat[2, "G", "upper"] - pNewLat[2, "G", "est"],
	qnorm(.975) * 0.30685, 1e-3)

#--- newdata as MxData matches the data.frame path ---------------------------------
pNewMx <- predict(defRun, newdata=mxData(newDat, type='raw'), type='latent')
omxCheckCloseEnough(pNewMx, pNewLat)

#--- the caller's model keeps its own data ------------------------------------------
omxCheckEquals(nrow(defRun$data$observed), nrow(trainDat))

#--- newdata must carry every manifest and definition variable ------------------------
omxCheckError(predict(defRun, newdata=newDat[, c("x2", "d")]), "needs these variables")
omxCheckError(predict(defRun, newdata=newDat[, c("x1", "x2")]), "needs these variables")
charDat <- newDat
charDat$x1 <- c("a", "b")
omxCheckError(predict(defRun, newdata=charDat), "needs numeric newdata")
omxCheckError(predict(defRun, newdata=as.matrix(newDat)), "must be a data.frame or MxData")
omxCheckError(predict(defRun, newdata=mxData(matrix(c(1, .5, .5, 1), 2, 2),
	type='cov', numObs=50)), "must hold raw (not summary) data")


#------------------------------------------------------------------------------
# Models fitted on summary statistics predict onto newdata without model data
covModel <- mxModel("predCov", type="RAM",
	manifestVars=c("x1", "x2"), latentVars="G",
	mxPath(from="G", to=c("x1", "x2"), free=FALSE, values=c(.7, .8)),
	mxPath(from=c("x1", "x2"), arrows=2, free=FALSE, values=c(.51, .36)),
	mxPath(from="G", arrows=2, free=FALSE, values=1),
	mxPath(from="one", to=c("x1", "x2", "G"), free=FALSE, values=0),
	mxData(matrix(c(1, .56, .56, 1), 2, 2,
		dimnames=list(c("x1", "x2"), c("x1", "x2"))),
		type="cov", numObs=200, means=c(x1=0, x2=0)))
covRun <- mxRun(covModel, silent=TRUE)

omxCheckError(predict(covRun), "raw data in the model or 'newdata'")
pCov <- predict(covRun, newdata=data.frame(x1=1, x2=-0.5), type='observed')
omxCheckCloseEnough(pCov[1, "x1", "est"], -0.28)
omxCheckCloseEnough(pCov[1, "x2", "est"], 0.56)
