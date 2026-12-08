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
# Joint implied moments of a RAM structure (predict() support work unit 1)
#
# Pure base-R checks: hand-built A/S/M matrices with hand-computed answers.
# No model run, no compiled code.

library(OpenMx)
library(testthat)
context("PredictRAMMoments")
suppressWarnings(RNGversion("3.5"))

skip_on_cran()

# One factor G with two indicators: loadings .7 and .8, residual
# variances .51 and .36, var(G) = 1, all means zero.
vars <- c("x1", "x2", "G")
A <- matrix(0, 3, 3, dimnames=list(vars, vars))
A["x1", "G"] <- 0.7
A["x2", "G"] <- 0.8
S <- diag(c(0.51, 0.36, 1.0))
M <- matrix(c(0, 0, 0), nrow=1)

got <- imxRAMImpliedMoments(A, S, M, vars)

# Lambda Phi Lambda' + Theta by hand
expectedManifest <- matrix(c(1.00, 0.56,
                             0.56, 1.00), 2, 2, byrow=TRUE)
omxCheckCloseEnough(got$Sigma[c("x1", "x2"), c("x1", "x2")], expectedManifest)
omxCheckCloseEnough(got$Sigma["x1", "G"], 0.7)
omxCheckCloseEnough(got$Sigma["x2", "G"], 0.8)
omxCheckCloseEnough(got$Sigma["G", "G"], 1.0)
omxCheckCloseEnough(got$mu, c(x1=0, x2=0, G=0))

# Nonzero intercepts and latent mean flow through (I - A)^{-1}
M2 <- matrix(c(0.5, -0.5, 1.0), nrow=1)
got2 <- imxRAMImpliedMoments(A, S, M2, vars)
omxCheckCloseEnough(got2$mu, c(x1=1.2, x2=0.3, G=1.0))
# Covariance does not depend on M
omxCheckCloseEnough(got2$Sigma, got$Sigma)

# Dimnames are attached even when the inputs carry none
plainA <- unname(A)
plainS <- unname(S)
plaingot <- imxRAMImpliedMoments(plainA, plainS, as.numeric(M), vars)
omxCheckEquals(names(plaingot$mu), vars)
omxCheckEquals(rownames(plaingot$Sigma), vars)
omxCheckCloseEnough(plaingot$Sigma, got$Sigma)

# Contract violations fail loudly
omxCheckError(imxRAMImpliedMoments(A[1:2, ], S, M, vars), "'A' must be a square matrix")
omxCheckError(imxRAMImpliedMoments(A, S, M[, 1:2], vars), "'M' must hold one mean")
feedback <- A
feedback["G", "x1"] <- 1 / 0.7  # (I - A) singular: unit-gain loop x1 -> G -> x1
omxCheckError(imxRAMImpliedMoments(feedback, S, M, vars), "(I - A) is singular")
badS <- S
badS[1, 1] <- NA_real_
omxCheckError(imxRAMImpliedMoments(A, badS, M, vars), "must hold finite values")
