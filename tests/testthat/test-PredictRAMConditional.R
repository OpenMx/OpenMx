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
# Gaussian conditioning primitive (predict() support work unit 2)
#
# Hand-computed answers, no model run. The one-factor moments match the
# work-unit-1 toy: loadings .7/.8, residuals .51/.36, var(G) = 1, means 0.

library(OpenMx)
library(testthat)
context("PredictRAMConditional")
suppressWarnings(RNGversion("3.5"))

skip_on_cran()

mu <- c(x1=0, x2=0, G=0)
Sigma <- matrix(c(1.00, 0.56, 0.70,
                  0.56, 1.00, 0.80,
                  0.70, 0.80, 1.00), 3, 3, byrow=TRUE,
                dimnames=list(c("x1", "x2", "G"), c("x1", "x2", "G")))

# Bivariate slice: E[x2 | x1 = 1] = .56, se = sqrt(1 - .56^2)
got <- imxGaussianConditional(mu, Sigma, c(x1=1, x2=NA), "x2")
omxCheckCloseEnough(got$est, c(x2=0.56))
omxCheckCloseEnough(got$se, c(x2=sqrt(1 - 0.56^2)))

# Latent given both manifests: E[G | x1 = 1, x2 = -.5] ~= .0699, se ~= .5172
got <- imxGaussianConditional(mu, Sigma, c(x1=1, x2=-0.5), "G")
omxCheckCloseEnough(got$est, c(G=0.06993), 1e-4)
omxCheckCloseEnough(got$se, c(G=0.51719), 1e-4)

# Fully missing row falls back to the marginal moments
got <- imxGaussianConditional(mu, Sigma, c(x1=NA, x2=NA), "G")
omxCheckCloseEnough(got$est, c(G=0))
omxCheckCloseEnough(got$se, c(G=1))

# Observed targets are conditioned on the *other* manifests only:
# E[x1 | x2 = 2] = .56 * 2, ignoring the observed x1 = 9
got <- imxGaussianConditional(mu, Sigma, c(x1=9, x2=2), "x1")
omxCheckCloseEnough(got$est, c(x1=1.12))
omxCheckCloseEnough(got$se, c(x1=sqrt(1 - 0.56^2)))

# Unknown targets and redundant (singular) conditioning sets fail loudly
omxCheckError(imxGaussianConditional(mu, Sigma, c(x1=1), "nope"), "must name a variable")
dupSigma <- Sigma
dupSigma["x2", ] <- dupSigma["x1", ]
dupSigma[, "x2"] <- dupSigma[, "x1"]
omxCheckError(imxGaussianConditional(mu, dupSigma, c(x1=1, x2=1), "G"), "singular")
