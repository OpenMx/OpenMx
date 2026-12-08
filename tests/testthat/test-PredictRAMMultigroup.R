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
# predict() for multigroup RAM models (work unit 5)
#
# One prediction array per group, named by group; each matches predicting
# from that group directly. Fixed parameters keep every group a closed form.

library(OpenMx)
library(testthat)
context("PredictRAMMultigroup")
suppressWarnings(RNGversion("3.5"))

skip_on_cran()

makeGroup <- function(name, loading) {
	mxModel(name, type="RAM",
		manifestVars=c("x1", "x2"), latentVars="G",
		mxPath(from="G", to=c("x1", "x2"), free=FALSE, values=c(loading, .8)),
		mxPath(from=c("x1", "x2"), arrows=2, free=FALSE, values=c(.51, .36)),
		mxPath(from="G", arrows=2, free=FALSE, values=1),
		mxPath(from="one", to=c("x1", "x2", "G"), free=FALSE, values=0),
		mxData(data.frame(x1=c(1, NA), x2=c(-0.5, 2)), type="raw"))
}

mgModel <- mxModel("predMG", makeGroup("g1", .7), makeGroup("g2", .4),
	mxFitFunctionMultigroup(c("g1", "g2")))
mgRun <- mxRun(mgModel, silent=TRUE)

#--- one named array per group -----------------------------------------------------
pMG <- predict(mgRun, type='observed')
omxCheckEquals(sort(names(pMG)), c("g1", "g2"))
omxCheckEquals(dim(pMG$g1), c(2, 2, 3))
omxCheckEquals(dim(pMG$g2), c(2, 2, 3))

#--- each group matches a direct prediction ------------------------------------------
omxCheckCloseEnough(pMG$g1, predict(mgRun$g1, type='observed'))
omxCheckCloseEnough(pMG$g2, predict(mgRun$g2, type='observed'))

#--- groups genuinely differ: E[x2 | x1 = 1] is cov/var -------------------------------
omxCheckCloseEnough(pMG$g1[1, "x2", "est"], 0.56)
omxCheckCloseEnough(pMG$g2[1, "x2", "est"], 0.32 / (0.4^2 + 0.51))

#--- latent type and shared newdata route per group --------------------------------------
pMGLat <- predict(mgRun, type='latent')
omxCheckEquals(dim(pMGLat$g1), c(2, 1, 3))
omxCheckCloseEnough(pMGLat$g2, predict(mgRun$g2, type='latent'))

nd <- data.frame(x1=0, x2=0)
pMGNew <- predict(mgRun, newdata=nd, type='latent')
omxCheckCloseEnough(pMGNew$g1, predict(mgRun$g1, newdata=nd, type='latent'))
